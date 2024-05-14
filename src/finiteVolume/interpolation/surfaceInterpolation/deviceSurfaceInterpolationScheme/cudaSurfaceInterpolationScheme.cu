/*---------------------------------------------------------------------------*\
  =========                 |
  \\      /  F ield         | OpenFOAM: The Open Source CFD Toolbox
   \\    /   O peration     |
    \\  /    A nd           | www.openfoam.com
     \\/     M anipulation  |
-------------------------------------------------------------------------------
    Copyright (C) 2011-2016 OpenFOAM Foundation
    Copyright (C) 2017-2022 OpenCFD Ltd.
    Copyright (C) 2022-2023 Cineca
-------------------------------------------------------------------------------
License
    This file is part of OpenFOAM.

    OpenFOAM is free software: you can redistribute it and/or modify it
    under the terms of the GNU General Public License as published by
    the Free Software Foundation, either version 3 of the License, or
    (at your option) any later version.

    OpenFOAM is distributed in the hope that it will be useful, but WITHOUT
    ANY WARRANTY; without even the implied warranty of MERCHANTABILITY or
    FITNESS FOR A PARTICULAR PURPOSE.  See the GNU General Public License
    for more details.

    You should have received a copy of the GNU General Public License
    along with OpenFOAM.  If not, see <http://www.gnu.org/licenses/>.

\*---------------------------------------------------------------------------*/


// ************************************************************************* //

#include "deviceSurfaceInterpolationScheme.H"
#include "deviceField.H"
#include "kernels.H"
#include "global.cuh"

// * * * * * * * * * * * * * * * * CUDA Kernels  * * * * * * * * * * * * * * //

template <int nComps>
__global__
void cudaInterpolateInternal
(
    const int            nInternalFaces,
    const int *    const owner,
    const int *    const neighbour,
    const double * const vf,
    const double * const weights,
          double * const sf
)
{
    int facei = blockIdx.x * blockDim.x + threadIdx.x;
    if (facei < nInternalFaces)
    {
        // Extract indices
        int own = owner[facei];
        int nei = neighbour[facei];

        // Get the interpolation coefficient
        double weight = weights[facei];

        for (int cmpt = 0; cmpt<nComps; ++cmpt)
        {
            sf[cmpt + facei*nComps] = weight * (vf[cmpt + own*nComps] - vf[cmpt + nei*nComps])
                                    + vf[cmpt + nei*nComps];
        }
    }
    return;
}

template <int nComps>
__global__
void cudaInterpolateBoundary
(
    const int            nBoundaryFaces,
    const double * const vf,
          double * const sf
)
{
    int facei = blockIdx.x * blockDim.x + threadIdx.x;
    if (facei < nBoundaryFaces)
    {
        for (int cmpt = 0; cmpt < nComps; ++cmpt)
        {
            sf[cmpt + facei*nComps] = vf[cmpt + facei*nComps];
        }
    }
    return;
}

template <int nComps, int nCompsRes>
__global__
void cudaDotInterpolateInternal
(
    const int            nInternalFaces,
    const int *    const owner,
    const int *    const neighbour,
    const double * const Sf,
    const double * const vf,
    const double * const weights,
          double * const sf
)
{
    int facei = blockIdx.x * blockDim.x + threadIdx.x;
    if (facei < nInternalFaces)
    {
        // Extract indices
        int own = owner[facei];
        int nei = neighbour[facei];

        for (int rcmpt=0; rcmpt<nCompsRes; ++rcmpt)
        {
            sf[rcmpt + nCompsRes*facei] = 0.;
            for (int cmpt = 0; cmpt < 3; ++cmpt)
            {
                sf[rcmpt + nCompsRes*facei] += Sf[cmpt + facei*3] *
                        (weights[facei] *
                        (vf[rcmpt + nCompsRes*cmpt + own*nComps] -
                         vf[rcmpt + nCompsRes*cmpt + nei*nComps]) +
                         vf[rcmpt + nCompsRes*cmpt + nei*nComps]) ;
            }
        }
    }
}

template <int nComps,int nCompsRes>
__global__
void cudaDotInterpolateBoundary
(
    const int            nPatchFaces,
    const double * const Sf,
    const double * const vf,
          double * const sf
)
{
    int facei = blockIdx.x * blockDim.x + threadIdx.x;
    if (facei < nPatchFaces)
    {
        for (int rcmpt=0; rcmpt<nCompsRes; ++rcmpt)
        {
            sf[rcmpt + nCompsRes*facei] = 0.;
            for (int cmpt = 0; cmpt < 3; ++cmpt)
            {
                sf[rcmpt + nCompsRes*facei] += Sf[cmpt + facei*3] *
                        vf[rcmpt + nCompsRes*cmpt + facei*nComps];
            }
        }
    }
}

template <int nComps,int nCompsRes>
__global__
void cudaDotInterpolateCoupledBoundary
(
    const int            nPatchFaces,
    const double * const Sf,
    const double * const vfInt,
    const double * const vfNei,
    const double * const pLambda,
          double * const sf
)
{
    int facei = blockIdx.x * blockDim.x + threadIdx.x;
    if (facei < nPatchFaces)
    {
        const double t = pLambda[facei];
        for (int rcmpt=0; rcmpt<nCompsRes; ++rcmpt)
        {
            sf[rcmpt + nCompsRes*facei] = 0.;
            for (int cmpt = 0; cmpt < 3; ++cmpt)
            {
                const double rightElem = vfNei[rcmpt + nCompsRes*cmpt + facei*nComps]*(1-t) +
                        vfInt[rcmpt + nCompsRes*cmpt + facei*nComps]*t;
                sf[rcmpt + nCompsRes*facei] += Sf[cmpt + facei*3] * rightElem;
            }
        }
    }
}

template <int nComps>
__global__
void cudaInterpolateCoupledBoundary
(
    const int            nPatchFaces,
    const double * const vfInt,
    const double * const vfNei,
    const double * const pLambda,
          double * const sf
)
{
    int facei = blockIdx.x * blockDim.x + threadIdx.x;
    if (facei < nPatchFaces)
    {
        const double t = pLambda[facei];
        for (int cmpt = 0; cmpt < nComps; ++cmpt)
        {
            sf[facei*nComps + cmpt] = vfNei[facei*nComps + cmpt]*(1-t) + vfInt[facei*nComps + cmpt]*t;
        }
    }
}
// * * * * * * * * * * * * * * * Member Functions  * * * * * * * * * * * * * //

template<class Type>
Foam::tmp
<
    Foam::deviceGeometricField
    <
        typename Foam::innerProduct<Foam::vector, Type>::type,
        Foam::fvsPatchField,
        Foam::surfaceMesh
    >
>
Foam::deviceSurfaceInterpolationScheme<Type>::dotInterpolate
(
     const Foam::deviceGeometricField<Foam::vector, fvsPatchField, surfaceMesh>& Sf,
     const Foam::deviceGeometricField<Type, fvPatchField, volMesh>& vf,
     const Foam::tmp<Foam::deviceGeometricField<Foam::scalar, fvsPatchField, surfaceMesh>>& tlambdas
)
{
    tmp
    <
        deviceGeometricField
        <
            typename Foam::innerProduct<Foam::vector, Type>::type,
            fvsPatchField,
            surfaceMesh
        >
    > tsf
    (
        new deviceGeometricField
        <
            typename Foam::innerProduct<Foam::vector, Type>::type,
            fvsPatchField,
            surfaceMesh
        >
        (
            vf.name(),
            vf.mesh()
        )
    );

    const label nFaces = vf.mesh().nInternalFaces();

    const deviceField<label>& owner = vf.mesh().owner();
    const deviceField<label>& neighbour = vf.mesh().neighbour();
    const deviceField<vector>& Sfi = Sf.internalField();
    const deviceField<Type>& vfi = vf.internalField();
    const deviceField<scalar>& lambda = tlambdas.cref().internalField();
    deviceField<typename innerProduct<vector, Type>::type>& sfi = tsf.ref().internalField();

// --------------------------------------------------------------------------------------------
    const label nComps = pTraits<Type>::nComponents;
    const label nCompsRes = pTraits<typename Foam::innerProduct<Foam::vector, Type>::type>::nComponents;
    int numBlocks = (nFaces + NUM_THREADS_PER_BLOCK - 1) / NUM_THREADS_PER_BLOCK;
    cudaDotInterpolateInternal<nComps,nCompsRes><<<numBlocks, NUM_THREADS_PER_BLOCK>>>
    (
        nFaces,
        owner.cdata(),
        neighbour.cdata(),
        reinterpret_cast<const double*>(Sfi.cdata()),
        reinterpret_cast<const double*>(vfi.cdata()),
        lambda.cdata(),
        reinterpret_cast<double*>(sfi.data())
    );
    CHECK_LAST_CUDA_ERROR();
    deviceSynchronize();
// --------------------------------------------------------------------------------------------

    const label numPatches = vf.mesh().boundaryMesh().size();
    for (label patchi = 0; patchi < numPatches; ++patchi)
    {       
        const label patchSize = vf.mesh().boundaryMesh()[patchi].size();
        const bool sync = ((patchi + 1) == numPatches);

        const deviceField<vector>& pSf = Sf.boundaryField()[patchi];
        deviceField<typename innerProduct<vector, Type>::type>& psf = tsf.ref().boundaryField()[patchi];

        if (vf.boundaryField()[patchi].coupled())
        {        
            tmp<deviceField<Type>> tpvfInt = vf.boundaryField()[patchi].patchInternalField();
            const deviceField<Type>& pvfInt = tpvfInt.cref();
            tmp<deviceField<Type>> tpvfNei = vf.boundaryField()[patchi].patchNeighbourField();
            const deviceField<Type>& pvfNei = tpvfNei.cref();
            const deviceField<scalar>& pLambda = tlambdas.cref().boundaryField()[patchi];

// --------------------------------------------------------------------------------------------
            if (patchSize)
            {
                int numBlocks = (patchSize + NUM_THREADS_PER_BLOCK - 1) / NUM_THREADS_PER_BLOCK;
                const label nComps = pTraits<Type>::nComponents;
                const label nCompsRes = pTraits<typename Foam::innerProduct<Foam::vector, Type>::type>::nComponents;
 
                cudaDotInterpolateCoupledBoundary<nComps,nCompsRes><<<numBlocks, NUM_THREADS_PER_BLOCK>>>
                (
                    patchSize,
                    reinterpret_cast<const double*>(pSf.cdata()),
                    reinterpret_cast<const double*>(pvfInt.cdata()),
                    reinterpret_cast<const double*>(pvfNei.cdata()),
                    pLambda.cdata(),
                    reinterpret_cast<double*>(psf.data())
                );
                CHECK_LAST_CUDA_ERROR();
            }
            if (sync)
                deviceSynchronize();
// --------------------------------------------------------------------------------------------

        }
        else
        {
            const deviceField<Type>& pvf = vf.boundaryField()[patchi];

// --------------------------------------------------------------------------------------------
            if (patchSize)
            {
                int numBlocks = (patchSize + NUM_THREADS_PER_BLOCK - 1) / NUM_THREADS_PER_BLOCK;
                const label nComps = pTraits<Type>::nComponents;
                const label nCompsRes = pTraits<typename Foam::innerProduct<Foam::vector, Type>::type>::nComponents;

                cudaDotInterpolateBoundary<nComps,nCompsRes><<<numBlocks, NUM_THREADS_PER_BLOCK>>>
                (
                    vf.mesh().boundaryMesh()[patchi].size(),
                    reinterpret_cast<const double*>(Sf.boundaryField()[patchi].cdata()),
                    reinterpret_cast<const double*>(vf.boundaryField()[patchi].cdata()),
                    reinterpret_cast<double*>(tsf.ref().boundaryField()[patchi].data())
                );
                CHECK_LAST_CUDA_ERROR();
            }
            if (sync)
                deviceSynchronize();
// --------------------------------------------------------------------------------------------

        }
    }

    return tsf;
}

template<class Type>
Foam::tmp
<
    Foam::deviceGeometricField
    <
        typename Foam::innerProduct<Foam::vector, Type>::type,
        Foam::fvsPatchField,
        Foam::surfaceMesh
    >
>
Foam::deviceSurfaceInterpolationScheme<Type>::dotInterpolate
(
    const Foam::deviceGeometricField<Foam::vector, fvsPatchField, surfaceMesh>& Sf,
    const deviceGeometricField<Type, fvPatchField, volMesh>& vf
) const
{
    if (deviceSurfaceInterpolationScheme<Type>::debug)
    {
        InfoInFunction
            << "Interpolating "
            // << vf.type() << " "
            << vf.name()
            << " from cells to faces"
            << endl;
    }

    tmp
    <
        deviceGeometricField
        <
            typename Foam::innerProduct<Foam::vector, Type>::type,
            fvsPatchField,
            surfaceMesh
        >
    > tsf = dotInterpolate(Sf, vf, weights(vf));

    // tsf.ref().oriented() = Sf.oriented();

    if (corrected())
    {
        Info << "Missing explicit correction implementation" << nl;
        // tsf.ref() += Sf & correction(vf);
    }

    return tsf;
}

template<class Type>
Foam::tmp<Foam::deviceGeometricField<Type, Foam::fvsPatchField, Foam::surfaceMesh>>
Foam::deviceSurfaceInterpolationScheme<Type>::interpolate
(
    const deviceGeometricField<Type, fvPatchField, volMesh>& vf,
    const tmp<deviceSurfaceScalarField>& tlambdas
)
{
    tmp
    <
        deviceGeometricField
        <
            Type,
            fvsPatchField,
            surfaceMesh
        >
    > tsf
    (
        new deviceGeometricField
        <
            Type,
            fvsPatchField,
            surfaceMesh
        >
        (
            vf.name(),
            vf.mesh()
        )
    );

    const label nFaces = vf.mesh().nInternalFaces();

    const deviceField<label>& owner = vf.mesh().owner();
    const deviceField<label>& neighbour = vf.mesh().neighbour();
    const deviceField<Type>& vfi = vf.internalField();
    const deviceField<scalar>& lambda = tlambdas.cref().internalField();
    deviceField<Type>& sfi = tsf.ref().internalField();

// --------------------------------------------------------------------------------------------
    const label nComps = pTraits<Type>::nComponents;
    int numBlocks = (nFaces + NUM_THREADS_PER_BLOCK - 1) / NUM_THREADS_PER_BLOCK;
    cudaInterpolateInternal<nComps><<<numBlocks, NUM_THREADS_PER_BLOCK>>>
    (
        nFaces,
        owner.cdata(),
        neighbour.cdata(),
        reinterpret_cast<const double *>(vfi.cdata()),
        reinterpret_cast<const double *>(lambda.cdata()),
        reinterpret_cast<double *>(sfi.data())
    );
    CHECK_LAST_CUDA_ERROR();
    deviceSynchronize();
// --------------------------------------------------------------------------------------------

    const label numPatches = vf.mesh().boundaryMesh().size();
    for (label patchi = 0; patchi < numPatches; ++patchi)
    {
        const label patchSize = vf.mesh().boundaryMesh()[patchi].size();
        const bool sync = ((patchi + 1) == numPatches);
    
        deviceField<Type>& psf = tsf.ref().boundaryField()[patchi];
    
        if (vf.boundaryField()[patchi].coupled())
        {
<<<<<<< HEAD
	    tmp<deviceField<Type>> patchIntFld = vf.boundaryField()[patchi].patchInternalField();
            const double* vfIntPtr = reinterpret_cast<const double*>(patchIntFld.ref().cdata());
            const double* vfNeiPtr = reinterpret_cast<const double*>(vf.boundaryField()[patchi].patchNeighbourField()().cdata());
            const double* pLambda = reinterpret_cast<const double*>(tlambdas.cref().boundaryField()[patchi].cdata());
            cudaInterpolateCoupledBoundary<nComps><<<numBlocks, NUM_THREADS_PER_BLOCK>>>
            (
                vf.mesh().boundaryMesh()[patchi].size(),
                vfNeiPtr,
                vfIntPtr,
                pLambda,
                reinterpret_cast<double*>(tsf.ref().boundaryField()[patchi].data())
            );
            CHECK_LAST_CUDA_ERROR();
=======
            tmp<deviceField<Type>> tpvfInt = vf.boundaryField()[patchi].patchInternalField();
            const deviceField<Type>& pvfInt = tpvfInt.cref();
            tmp<deviceField<Type>> tpvfNei = vf.boundaryField()[patchi].patchNeighbourField();
            const deviceField<Type>& pvfNei = tpvfNei.cref();
            const deviceField<scalar>& pLambda = tlambdas.cref().boundaryField()[patchi];

// --------------------------------------------------------------------------------------------
            if (patchSize)
            {
                int numBlocks = (patchSize + NUM_THREADS_PER_BLOCK - 1) / NUM_THREADS_PER_BLOCK;
                const label nComps = pTraits<Type>::nComponents;

                cudaInterpolateCoupledBoundary<nComps><<<numBlocks, NUM_THREADS_PER_BLOCK>>>
                (
                    patchSize,
                    reinterpret_cast<const double *>(pvfInt.cdata()),
                    reinterpret_cast<const double *>(pvfNei.cdata()),
                    pLambda.cdata(),
                    reinterpret_cast<double *>(psf.data())
                );
                CHECK_LAST_CUDA_ERROR();
            }
            if (sync)
                deviceSynchronize();
// --------------------------------------------------------------------------------------------
>>>>>>> 30609cf6 (ENH: CPU and GPU kernels for deviceFvMatrix class use Foam native types (Issue #32).)
        }
        else
        {
            const deviceField<Type>& pvf = vf.boundaryField()[patchi];

// --------------------------------------------------------------------------------------------
            if (patchSize)
            {
                int numBlocks = (patchSize + NUM_THREADS_PER_BLOCK - 1) / NUM_THREADS_PER_BLOCK;
                const label nComps = pTraits<Type>::nComponents;

                cudaInterpolateBoundary<nComps><<<numBlocks, NUM_THREADS_PER_BLOCK>>>
                (
                    patchSize,
                    reinterpret_cast<const double *>(pvf.cdata()),
                    reinterpret_cast<double *>(psf.data())
                );
                CHECK_LAST_CUDA_ERROR();
            }
            if (sync)
                deviceSynchronize();
// --------------------------------------------------------------------------------------------

        }
    }

    return tsf;
}

template<class Type>
Foam::tmp<Foam::deviceGeometricField<Type, Foam::fvsPatchField, Foam::surfaceMesh>>
Foam::deviceSurfaceInterpolationScheme<Type>::interpolate
(
    const deviceGeometricField<Type, fvPatchField, volMesh>& vf
) const
{
    if (deviceSurfaceInterpolationScheme<Type>::debug)
    {
        InfoInFunction
            << "Interpolating "
            // << vf.type() << " "
            << vf.name()
            << " from cells to faces"
            << endl;
    }

    tmp<deviceGeometricField<Type, fvsPatchField, surfaceMesh>> tsf
        = interpolate(vf, weights(vf));

    if (corrected())
    {
        Info << "Missing explicit correction implementation" << nl;
        // tsf.ref() += correction(vf);
    }

    return tsf;
}
// * * * * * * * * * * * *  Explicit instantiations * * * * * * * * * * * *  //

#define makecudaSurfaceInterpolationSchemeDotInterpolate(Type)                     \
    template Foam::tmp                                                             \
    <                                                                              \
        Foam::deviceGeometricField                                                 \
        <                                                                          \
            typename Foam::innerProduct<Foam::vector, Foam::Type>::type,           \
            Foam::fvsPatchField,                                                   \
            Foam::surfaceMesh                                                      \
        >                                                                          \
    >                                                                              \
    Foam::deviceSurfaceInterpolationScheme<Foam::Type>::dotInterpolate             \
    (                                                                              \
        const deviceGeometricField<Foam::vector, fvsPatchField, surfaceMesh>& Sf,  \
        const deviceGeometricField<Foam::Type, fvPatchField, volMesh>& vf          \
    ) const;

#define makecudaSurfaceInterpolationSchemeInterpolate(Type)                                             \
    template Foam::tmp<Foam::deviceGeometricField<Foam::Type, Foam::fvsPatchField, Foam::surfaceMesh>>  \
    Foam::deviceSurfaceInterpolationScheme<Foam::Type>::interpolate                                     \
    (                                                                                                   \
        const deviceGeometricField<Foam::Type, fvPatchField, volMesh>& vf                               \
    ) const;

#define makecudaSurfaceInterpolationScheme(Type)           \
    makecudaSurfaceInterpolationSchemeDotInterpolate(Type) \
    makecudaSurfaceInterpolationSchemeInterpolate(Type)    \

makecudaSurfaceInterpolationScheme(scalar)
makecudaSurfaceInterpolationScheme(vector)
makecudaSurfaceInterpolationScheme(tensor)

// ************************************************************************* //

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
#include "cudaField.H"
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
    const int            beginFace,
    const int            endFace,
    const double * const vf,
          double * const sf
)
{
    int nBoundaryFaces = endFace - beginFace;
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

template <int nComps>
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
        for (int fqa0; facei < nInternalFaces; ++facei)
        {
            // Extract indices
            int own = owner[facei];
            int nei = neighbour[facei];

            sf[facei] = 0.;
            for (int cmpt = 0; cmpt < nComps; ++cmpt)
            {
                sf[facei] += Sf[cmpt + facei*3] * (weights[facei]*(vf[cmpt + own*nComps] - vf[cmpt + nei*nComps])
                            + vf[cmpt + nei*nComps]);
            }
        }
    }
}

template <int nComps>
__global__
void cudaDotInterpolateBoundary
(
    const int            beginFace,
    const int            endFace,
    const double * const Sf,
    const double * const vf,
          double * const sf
)
{
    int iLocFace = blockIdx.x * blockDim.x + threadIdx.x;
    int facei = beginFace + iLocFace;
    if (facei < endFace)
    {
        sf[iLocFace] = 0.;
        for (int cmpt = 0; cmpt < nComps; ++cmpt)
        {
            sf[iLocFace] += Sf[cmpt + facei*3] * vf[cmpt + iLocFace*nComps];
        }
    }
}

// * * * * * * * * * * * * * * * Member Functions  * * * * * * * * * * * * * //

template<template<class> class deviceField, class Type>
Foam::tmp
<
    Foam::deviceSurfaceField
    <
        deviceField,
        typename Foam::innerProduct<Foam::vector, Type>::type
    >
>
Foam::deviceSurfaceInterpolationScheme<deviceField, Type>::dotInterpolate
(
    const deviceField<Foam::vector>& Sf,
    const deviceVolumeField<deviceField, Type>& vf
) const
{
    if (deviceSurfaceInterpolationScheme<deviceField, Type>::debug)
    {
        InfoInFunction
            << "Interpolating "
            // << vf.type() << " "
            << vf.name()
            << " from cells to faces"
            << endl;
    }

    Info << "Foam::deviceSurfaceInterpolationScheme<deviceField, Type>::dotInterpolate" << nl;

    tmp
    <
        deviceSurfaceField
        <
            deviceField,
            typename Foam::innerProduct<Foam::vector, Type>::type
        >
    > tsf
    (
        new deviceSurfaceField
        <
            deviceField,
            typename Foam::innerProduct<Foam::vector, Type>::type
        >
        (
            vf.name(),
            vf.mesh()
        )
    );

    const label nComps = pTraits<typename Foam::innerProduct<Foam::vector, Type>::type>::nComponents;
    int numBlocks = vf.mesh().nInternalFaces() / NUM_THREADS_PER_BLOCK + 1;
    cudaDotInterpolateInternal<nComps><<<numBlocks, NUM_THREADS_PER_BLOCK>>>
    (
        vf.mesh().nInternalFaces(),
        vf.mesh().owner().cdata(),
        vf.mesh().neighbour().cdata(),
        reinterpret_cast<const double*>(vf.mesh().Sf().cdata()),
        reinterpret_cast<const double*>(vf.internalField().cdata()),
        reinterpret_cast<const double*>(this->weights(vf).internalField().cdata()),
        reinterpret_cast<double*>(tsf.ref().internalField().data())
    );
    CHECK_LAST_CUDA_ERROR();

    const label numPatches = vf.mesh().boundaryMesh().size();
    for (label patchi = 0; patchi < numPatches; ++patchi)
    {
        const label nComps = pTraits<typename Foam::innerProduct<Foam::vector, Type>::type>::nComponents;
        int beginFace = vf.mesh().boundaryMesh()[patchi].begin();
        int endFace = vf.mesh().boundaryMesh()[patchi].end();
        int numBlocks = (endFace - beginFace + 1) / NUM_THREADS_PER_BLOCK + 1;
        cudaDotInterpolateBoundary<nComps><<<numBlocks, NUM_THREADS_PER_BLOCK>>>
        (
            beginFace,
            endFace,
            reinterpret_cast<const double*>(vf.mesh().Sf().cdata()),
            reinterpret_cast<const double*>(vf.boundaryField()[patchi].cdata()),
            reinterpret_cast<double*>(tsf.ref().boundaryField()[patchi].data())
        );
        CHECK_LAST_CUDA_ERROR();
    }
    deviceSynchronize();

    // tsf.ref().oriented() = Sf.oriented();

    if (corrected())
    {
        Info << "Missing explicit correction implementation" << nl;
        // tsf.ref() += Sf & correction(vf);
    }

    return tsf;
}

template<template<class> class deviceField, class Type>
Foam::tmp<Foam::deviceSurfaceField<deviceField, Type>>
Foam::deviceSurfaceInterpolationScheme<deviceField, Type>::interpolate
(
    const deviceVolumeField<deviceField, Type>& vf
) const
{
    if (deviceSurfaceInterpolationScheme<deviceField, Type>::debug)
    {
        InfoInFunction
            << "Interpolating "
            // << vf.type() << " "
            << vf.name()
            << " from cells to faces"
            << endl;
    }

    Info << "Foam::deviceSurfaceInterpolationScheme<deviceField, Type>::interpolate" << nl;

    tmp<deviceSurfaceField<deviceField, Type>> tsf
    (
        new deviceSurfaceField<deviceField, Type>
        (
            vf.name(),
            vf.mesh()
        )
    );

    const label nComps = pTraits<Type>::nComponents;
    int numBlocks = vf.mesh().nInternalFaces() / NUM_THREADS_PER_BLOCK + 1;
    cudaInterpolateInternal<nComps><<<numBlocks, NUM_THREADS_PER_BLOCK>>>
    (
        vf.mesh().nInternalFaces(),
        vf.mesh().owner().cdata(),
        vf.mesh().neighbour().cdata(),
        reinterpret_cast<const double *>(vf.internalField().cdata()),
        reinterpret_cast<const double *>(vf.mesh().weights().internalField().cdata()),
        reinterpret_cast<double *>(tsf.ref().internalField().data())
    );
    CHECK_LAST_CUDA_ERROR();

    const label numPatches = vf.mesh().boundaryMesh().size();
    for (label patchi = 0; patchi < numPatches; ++patchi)
    {
        const label nComps = pTraits<Type>::nComponents;
        int beginFace = vf.mesh().boundaryMesh()[patchi].begin();
        int endFace = vf.mesh().boundaryMesh()[patchi].end();
        int numBlocks       = (endFace - beginFace + 1) / NUM_THREADS_PER_BLOCK + 1;
        cudaInterpolateBoundary<nComps><<<numBlocks, NUM_THREADS_PER_BLOCK>>>
        (
            beginFace,
            endFace,
            reinterpret_cast<const double *>(vf.boundaryField()[patchi].cdata()),
            reinterpret_cast<double *>(tsf.ref().boundaryField()[patchi].data())
        );
        CHECK_LAST_CUDA_ERROR();
    }
    deviceSynchronize();

    if (corrected())
    {
        Info << "Missing explicit correction implementation" << nl;
        // tsf.ref() += correction(vf);
    }

    return tsf;
}

// * * * * * * * * * * * *  Explicit instantiations * * * * * * * * * * * *  //

#define makecudaSurfaceInterpolationSchemeDotInterpolate(Type)                          \
    template Foam::tmp                                                                  \
    <                                                                                   \
        Foam::deviceSurfaceField                                                        \
        <                                                                               \
            Foam::cudaField,                                                            \
            typename Foam::innerProduct<Foam::vector, Foam::Type>::type                 \
        >                                                                               \
    >                                                                                   \
    Foam::deviceSurfaceInterpolationScheme<Foam::cudaField, Foam::Type>::dotInterpolate \
    (                                                                                   \
        const cudaField<Foam::vector>& Sf,                                              \
        const deviceVolumeField<cudaField, Foam::Type>& vf                              \
    ) const;

#define makecudaSurfaceInterpolationSchemeInterpolate(Type)                          \
    template Foam::tmp<Foam::deviceSurfaceField<Foam::cudaField, Foam::Type>>        \
    Foam::deviceSurfaceInterpolationScheme<Foam::cudaField, Foam::Type>::interpolate \
    (                                                                                \
        const deviceVolumeField<Foam::cudaField, Foam::Type>& vf                     \
    ) const;

#define makecudaSurfaceInterpolationScheme(Type)           \
    makecudaSurfaceInterpolationSchemeDotInterpolate(Type) \
    makecudaSurfaceInterpolationSchemeInterpolate(Type)    \

makecudaSurfaceInterpolationScheme(scalar)
makecudaSurfaceInterpolationScheme(vector)

// ************************************************************************* //

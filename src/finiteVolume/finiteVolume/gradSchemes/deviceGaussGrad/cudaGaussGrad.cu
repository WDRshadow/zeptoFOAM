/*---------------------------------------------------------------------------*\
  =========                 |
  \\      /  F ield         | OpenFOAM: The Open Source CFD Toolbox
   \\    /   O peration     |
    \\  /    A nd           | www.openfoam.com
     \\/     M anipulation  |
-------------------------------------------------------------------------------
    Copyright (C) 2011-2017 OpenFOAM Foundation
    Copyright (C) 2016-2022 OpenCFD Ltd.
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

#include "deviceGaussGrad.H"
#include "kernels.H"
#include "deviceField.H"
#include "global.cuh"

// * * * * * * * * * * * * * * * * CUDA Kernels  * * * * * * * * * * * * * * //

template<int nComps>
__global__
void cudaComputeGaussGradInternal
(
    const int            nInternalFaces,
    const int *    const owner,
    const int *    const neighbour,
    const double * const Sf,
    const double * const sf,
          double * const gGrad
)
{
    int facei = blockIdx.x * blockDim.x + threadIdx.x;
    if (facei < nInternalFaces)
    {
        // Get the indices of the previous and the next cell
        int own = owner[facei];
        int nei = neighbour[facei];

        double Sfssf[3*nComps];
        for(int cmpt=0; cmpt < nComps; ++cmpt)
        {
            Sfssf[3*cmpt + 0] = sf[cmpt + facei*nComps] * Sf[facei*3];
            Sfssf[3*cmpt + 1] = sf[cmpt + facei*nComps] * Sf[facei*3 + 1];
            Sfssf[3*cmpt + 2] = sf[cmpt + facei*nComps] * Sf[facei*3 + 2];
        }

        for(int cmpt=0; cmpt < nComps; ++cmpt)
        {
            atomicAdd(&gGrad[3*cmpt +     3*nComps*own], Sfssf[3*cmpt + 0]);
            atomicAdd(&gGrad[3*cmpt + 1 + 3*nComps*own], Sfssf[3*cmpt + 1]);
            atomicAdd(&gGrad[3*cmpt + 2 + 3*nComps*own], Sfssf[3*cmpt + 2]);

            atomicAdd(&gGrad[3*cmpt +     3*nComps*nei], -Sfssf[3*cmpt + 0]);
            atomicAdd(&gGrad[3*cmpt + 1 + 3*nComps*nei], -Sfssf[3*cmpt + 1]);
            atomicAdd(&gGrad[3*cmpt + 2 + 3*nComps*nei], -Sfssf[3*cmpt + 2]);
        }
    }
}


template<int nComps>
__global__
void cudaComputeGaussGradBoundary
(
    const int            beginFace,
    const int            endFace,
    const int *    const owner,
    const double * const Sf,
    const double * const sf,
          double * const gGrad
)
{
    int iLocFace = blockIdx.x * blockDim.x + threadIdx.x;
    int facei = beginFace + iLocFace;
    if (facei < endFace)
    {
        // Extract indices
        int own = owner[facei];

        double Sfssf[3*nComps];
        for(int cmpt=0; cmpt < nComps; ++cmpt)
        {
            Sfssf[3*cmpt + 0] = sf[cmpt + iLocFace*nComps] * Sf[iLocFace*3];
            Sfssf[3*cmpt + 1] = sf[cmpt + iLocFace*nComps] * Sf[iLocFace*3 + 1];
            Sfssf[3*cmpt + 2] = sf[cmpt + iLocFace*nComps] * Sf[iLocFace*3 + 2];
        }

        for(int cmpt=0; cmpt < nComps; ++cmpt)
        {
            atomicAdd(&gGrad[3*cmpt +     3*nComps*own], Sfssf[3*cmpt + 0]);
            atomicAdd(&gGrad[3*cmpt + 1 + 3*nComps*own], Sfssf[3*cmpt + 1]);
            atomicAdd(&gGrad[3*cmpt + 2 + 3*nComps*own], Sfssf[3*cmpt + 2]);
        }
    }
}

template<int nComps>
__global__
void cudaCorrectGaussGradBoundary
(
    const int            nPatchFaces,
    const int *    const owner,
    const double * const Sf,
    const double * const magSf,
    const double * const snGrad,
          double * const gGradbf
)
{
    int facei = blockIdx.x * blockDim.x + threadIdx.x;
    if (facei < nPatchFaces)
    {
        double magSfInverse = 1.0/magSf[facei];
        double nx = Sf[3*facei+0]*magSfInverse;
        double ny = Sf[3*facei+1]*magSfInverse;
        double nz = Sf[3*facei+2]*magSfInverse;

        for (int cmpt=0; cmpt<nComps; ++cmpt)
        {
            double gGradbfDotN = gGradbf[(3*facei+0)*nComps+cmpt]*nx;
            gGradbfDotN += gGradbf[(3*facei+1)*nComps+cmpt]*ny;
            gGradbfDotN += gGradbf[(3*facei+2)*nComps+cmpt]*nz;

            gGradbf[(3*facei+0)*nComps+cmpt] += nx*(snGrad[nComps*facei+cmpt] - gGradbfDotN);
            gGradbf[(3*facei+1)*nComps+cmpt] += ny*(snGrad[nComps*facei+cmpt] - gGradbfDotN);
            gGradbf[(3*facei+2)*nComps+cmpt] += nz*(snGrad[nComps*facei+cmpt] - gGradbfDotN);
        }
    }
}

// * * * * * * * * * * * *  Public Member Functions * * * * * * * * * * * *  //

template<class Type>
Foam::tmp
<
    Foam::deviceVolumeField
    <
        typename Foam::outerProduct<Foam::vector, Type>::type
    >
>
Foam::fv::deviceGaussGrad<Type>::gradf
(
    const deviceSurfaceField<Type>& ssf,
    const word& name
)
{
    typedef typename outerProduct<vector, Type>::type GradType;
    typedef deviceVolumeField<GradType> GradFieldType;

    const deviceMesh& mesh = ssf.mesh();

    tmp<GradFieldType> tgGrad
    (
        new GradFieldType
        (
            name,
            mesh,
            "zeroGradient"
        )
    );

    GradFieldType& gGrad = tgGrad.ref();

    const label nComps = pTraits<Type>::nComponents;
    int numBlocks = (ssf.mesh().nInternalFaces() + NUM_THREADS_PER_BLOCK - 1) / NUM_THREADS_PER_BLOCK;
    cudaComputeGaussGradInternal<nComps><<<numBlocks, NUM_THREADS_PER_BLOCK>>>
    (
        ssf.mesh().nInternalFaces(),
        ssf.mesh().owner().cdata(),
        ssf.mesh().neighbour().cdata(),
        reinterpret_cast<const double *>(ssf.mesh().Sf().internalField().cdata()),
        reinterpret_cast<const double *>(ssf.internalField().cdata()),
        reinterpret_cast<double *>(gGrad.internalField().data())
    );
    CHECK_LAST_CUDA_ERROR();
    deviceSynchronize();

    const label numPatches = ssf.mesh().boundaryMesh().size();
    for (label patchi = 0; patchi<numPatches; ++patchi)
    {
        const int beginFace = ssf.mesh().boundaryMesh()[patchi].begin();
        const int endFace = ssf.mesh().boundaryMesh()[patchi].end();
        int numBlocks = (endFace - beginFace + NUM_THREADS_PER_BLOCK) / NUM_THREADS_PER_BLOCK;
        cudaComputeGaussGradBoundary<nComps><<<numBlocks, NUM_THREADS_PER_BLOCK>>>
        (
            beginFace,
            endFace,
            ssf.mesh().owner().cdata(),
            reinterpret_cast<const double *>(ssf.mesh().Sf().boundaryField()[patchi].cdata()),
            reinterpret_cast<const double*>(ssf.boundaryField()[patchi].cdata()),
            reinterpret_cast<double *>(gGrad.internalField().data())
        );
        CHECK_LAST_CUDA_ERROR();
    }
    deviceSynchronize();

    gGrad.internalField() /= ssf.mesh().V();

    gGrad.correctBoundaryConditions();

    return tgGrad;
}

template<class Type>
void Foam::fv::deviceGaussGrad<Type>::correctBoundaryConditions
(
    const deviceVolumeField<Type>& vsf,
    deviceVolumeField
    <
        typename outerProduct<vector, Type>::type
    >& gGrad
)
{
    auto& gGradbf = gGrad.boundaryField();

    for (label patchi=0; patchi < vsf.boundaryField().numPatches(); ++patchi)
    {
        if (!vsf.boundaryField()[patchi].coupled() && vsf.mesh().boundaryMesh()[patchi].size())
        {
            const label nComps = pTraits<Type>::nComponents;
            int numBlocks = (vsf.mesh().boundaryMesh()[patchi].size() + NUM_THREADS_PER_BLOCK - 1) / NUM_THREADS_PER_BLOCK;
            cudaCorrectGaussGradBoundary<nComps><<<numBlocks, NUM_THREADS_PER_BLOCK>>>
            (
                vsf.mesh().boundaryMesh()[patchi].size(),
                vsf.mesh().owner().cdata(),
                reinterpret_cast<const double *>(vsf.mesh().Sf().boundaryField()[patchi].cdata()),
                vsf.mesh().magSf().boundaryField()[patchi].cdata(),
                reinterpret_cast<const double *>(vsf.boundaryField()[patchi].snGrad()().cdata()),
                reinterpret_cast<double *>(gGradbf[patchi].data())
            );
            CHECK_LAST_CUDA_ERROR();
            deviceSynchronize();
        }
    }
}

// * * * * * * * * * * * *  Explicit instantiations * * * * * * * * * * * *  //


template Foam::tmp
<
    Foam::deviceVolumeField
    <
        typename Foam::outerProduct<Foam::vector, Foam::scalar>::type
    >
>
Foam::fv::deviceGaussGrad<Foam::scalar>::gradf
(
    const deviceSurfaceField<Foam::scalar>& ssf,
    const word& name
);

template void Foam::fv::deviceGaussGrad<Foam::scalar>::correctBoundaryConditions
(
    const deviceVolumeField<Foam::scalar>& vsf,
    deviceVolumeField
    <
        typename outerProduct<Foam::vector, Foam::scalar>::type
    >& gGrad
);

template Foam::tmp
<
    Foam::deviceVolumeField
    <
        Foam::cudaField,
        typename Foam::outerProduct<Foam::vector, Foam::vector>::type
    >
>
Foam::fv::deviceGaussGrad<Foam::cudaField, Foam::vector>::gradf
(
    const deviceSurfaceField<Foam::cudaField, Foam::vector>& ssf,
    const word& name
);

template void Foam::fv::deviceGaussGrad<Foam::cudaField, Foam::vector>::correctBoundaryConditions
(
    const deviceVolumeField<Foam::cudaField, Foam::vector>& vsf,
    deviceVolumeField
    <
        Foam::cudaField,
        typename outerProduct<Foam::vector, Foam::vector>::type
    >& gGrad
);
// ************************************************************************* //

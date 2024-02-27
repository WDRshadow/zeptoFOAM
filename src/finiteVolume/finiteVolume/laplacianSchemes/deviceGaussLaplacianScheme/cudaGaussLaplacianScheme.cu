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

#include "deviceGaussLaplacianScheme.H"
#include "kernels.H"
#include "cudaField.H"
#include "global.cuh"

// * * * * * * * * * * * * * * * * CUDA Kernels  * * * * * * * * * * * * * * //

__global__
void cudaFvmLaplacianUncorrectedInternal
(
    const int            nInternalFaces,
    const int *    const owners,
    const int *    const neighs,
    const double * const gamma,
    const double * const faceAreas,
    const double * const deltaCoeffs,
          double * const diag,
          double * const upper
)
{
    int facei = blockIdx.x * blockDim.x + threadIdx.x;
    if (facei < nInternalFaces)
    {
        // Get the indices of the previous and the next cell
        int own = owners[facei];
        int nei = neighs[facei];

        // Compute contribution
        double gammaMagSfDeltaCoeffs = gamma[facei]*faceAreas[facei]*deltaCoeffs[facei];

        // Assembly contributions
        upper[facei] += gammaMagSfDeltaCoeffs;
        atomicAdd(&diag[own], -gammaMagSfDeltaCoeffs);
        atomicAdd(&diag[nei], -gammaMagSfDeltaCoeffs);
    }

    return;
}

template <int nComps>
__global__
void cudaFvmLaplacianUncorrectedBoundary
(
    const int            beginFace,
    const int            endFace,
    const int *    const owners,
    const double * const gamma,
    const double * const faceAreas,
    const double * const deltaCoeffs, // To remove
    const double * const gradientInternalCoeffs,
    const double * const gradientBoundaryCoeffs,
          double * const internalCoeffs,
          double * const diag,
          double * const boundaryCoeffs
)
{
    int iLocFace = blockIdx.x * blockDim.x + threadIdx.x;
    int facei = beginFace + iLocFace;
    if (facei < endFace)
    {
        // Extract indices
        int own = owners[facei];

        double gammaMagSf = gamma[iLocFace]*faceAreas[iLocFace];

        for(int cmpt=0; cmpt < nComps; ++cmpt)
        {
            internalCoeffs[cmpt + iLocFace*nComps] += gammaMagSf*gradientInternalCoeffs[cmpt + iLocFace*nComps];
            boundaryCoeffs[cmpt + iLocFace*nComps] += -gammaMagSf*gradientBoundaryCoeffs[cmpt + iLocFace*nComps];
        }
    }

    return;
}

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

namespace Foam
{

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

namespace fv
{

// * * * * * * * * * * * *  Public Member Functions * * * * * * * * * * * *  //

template<template<class> class deviceField, class Type, class GType>
tmp<deviceFvMatrix<deviceField, Type>>
deviceGaussLaplacianScheme<deviceField, Type, GType>::fvmLaplacianUncorrected
(
    const deviceSurfaceField<deviceField, GType>& gamma,
    const deviceSurfaceField<deviceField, GType>& deltaCoeffs,
    const deviceVolumeField<deviceField, Type>&  vf
)
{
    tmp<deviceFvMatrix<deviceField, Type>> tfvm
    (
        new deviceFvMatrix<deviceField, Type>
        (
            vf
        )
    );
    deviceFvMatrix<deviceField, Type>& fvm = tfvm.ref();

    int numBlocks       = (vf.mesh().nInternalFaces() + NUM_THREADS_PER_BLOCK - 1) / NUM_THREADS_PER_BLOCK;
    cudaFvmLaplacianUncorrectedInternal<<<numBlocks, NUM_THREADS_PER_BLOCK>>>
    (
        vf.mesh().nInternalFaces(),
        vf.mesh().owner().cdata(),
        vf.mesh().neighbour().cdata(),
        gamma.internalField().cdata(),
        vf.mesh().magSf().internalField().cdata(),
        deltaCoeffs.internalField().cdata(),
        fvm.diag().data(),
        fvm.upper().data()
    );
    CHECK_LAST_CUDA_ERROR();
    deviceSynchronize();

    const label numPatches = vf.mesh().boundaryMesh().size();
    const label nComps = pTraits<Type>::nComponents;
    for (label patchi = 0; patchi<numPatches; ++patchi)
    {
        int beginFace = vf.mesh().boundaryMesh()[patchi].begin();
        int endFace = vf.mesh().boundaryMesh()[patchi].end();
        int numBlocks = (endFace - beginFace + NUM_THREADS_PER_BLOCK) / NUM_THREADS_PER_BLOCK;

        if (vf.boundaryField()[patchi].coupled())
        {
            tmp<deviceField<Foam::scalar>> pDeltaCoeffs = deltaCoeffs.boundaryField()[patchi];
            cudaFvmLaplacianUncorrectedBoundary<nComps><<<numBlocks, NUM_THREADS_PER_BLOCK>>>
            (
                beginFace,
                endFace,
                vf.mesh().owner().cdata(),
                gamma.boundaryField()[patchi].cdata(),
                vf.mesh().magSf().boundaryField()[patchi].cdata(),
                deltaCoeffs.boundaryField()[patchi].cdata(),
                reinterpret_cast<const double*>(vf.boundaryField()[patchi].gradientInternalCoeffs(pDeltaCoeffs).cref().cdata()),
                reinterpret_cast<const double*>(vf.boundaryField()[patchi].gradientBoundaryCoeffs(pDeltaCoeffs).cref().cdata()),
                reinterpret_cast<double*>(fvm.internalCoeffs()[patchi].data()),
                fvm.diag().data(),
                reinterpret_cast<double*>(fvm.boundaryCoeffs()[patchi].data())
            );
            CHECK_LAST_CUDA_ERROR();
        }
        else
        {
            cudaFvmLaplacianUncorrectedBoundary<nComps><<<numBlocks, NUM_THREADS_PER_BLOCK>>>
            (
                beginFace,
                endFace,
                vf.mesh().owner().cdata(),
                gamma.boundaryField()[patchi].cdata(),
                vf.mesh().magSf().boundaryField()[patchi].cdata(),
                deltaCoeffs.boundaryField()[patchi].cdata(),
                reinterpret_cast<const double*>(vf.boundaryField()[patchi].gradientInternalCoeffs().cref().cdata()),
                reinterpret_cast<const double*>(vf.boundaryField()[patchi].gradientBoundaryCoeffs().cref().cdata()),
                reinterpret_cast<double*>(fvm.internalCoeffs()[patchi].data()),
                fvm.diag().data(),
                reinterpret_cast<double*>(fvm.boundaryCoeffs()[patchi].data())
            );
            CHECK_LAST_CUDA_ERROR();
        }
    }
    deviceSynchronize();

    return tfvm;
}
// * * * * * * * * * * * *  Explicit instantiations * * * * * * * * * * * *  //

#define makefvmLaplacianUncorrected(Type)                                    \
template tmp<deviceFvMatrix<cudaField, Type>>                                \
deviceGaussLaplacianScheme<cudaField, Type, scalar>::fvmLaplacianUncorrected \
(                                                                            \
    const deviceSurfaceField<cudaField, scalar>& gamma,                      \
    const deviceSurfaceField<cudaField, scalar>& deltaCoeffs,                \
    const deviceVolumeField<cudaField, Type>&  vf                            \
);

makefvmLaplacianUncorrected(scalar)
makefvmLaplacianUncorrected(vector)

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

} // End namespace fv

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

} // End namespace Foam

// ************************************************************************* //

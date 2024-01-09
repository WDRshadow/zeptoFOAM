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


#ifdef have_cuda
// ************************************************************************* //

#include "cudaGaussLaplacianSchemes.cuh"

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
    const double * const deltaCoeffs,
    const double * const gradientInternalCoeffs,
    const double * const gradientBoundaryCoeffs,
          double * const internalCoeffs,
          double * const diag,
          double * const source
)
{
    int iLocFace = blockIdx.x * blockDim.x + threadIdx.x;
    int facei = beginFace + iLocFace;
    if (facei < endFace)
    {
        // Extract indices
        int own = owners[facei];

        double gammaMagSf = gamma[iLocFace]*faceAreas[facei]*deltaCoeffs[iLocFace];

        // Error: a single matrix cannot be used with vector fields
        diag[own] -= gammaMagSf*gradientInternalCoeffs[0 + iLocFace*nComps];

        for(int cmpt=0; cmpt < nComps; ++cmpt)
        {
            internalCoeffs[cmpt + iLocFace*nComps] -= gammaMagSf*gradientInternalCoeffs[cmpt + iLocFace*nComps];    
	    source[cmpt + own*nComps] -= gammaMagSf*gradientBoundaryCoeffs[cmpt + iLocFace*nComps];
        }
    }

    return;
}

// * * * * * * * * * * * * * *  Wrapper functions * * * * * * * * * * * * * * //

void cudaKernels::fvmLaplacianUncorrectedInternal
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
    int numBlocks       = nInternalFaces / NUM_THREADS_PER_BLOCK + 1;
    cudaFvmLaplacianUncorrectedInternal<<<numBlocks, NUM_THREADS_PER_BLOCK>>>
    (
        nInternalFaces,
        owners,
        neighs,
        gamma,
        faceAreas,
        deltaCoeffs,
        diag,
        upper
    );
    CHECK_LAST_CUDA_ERROR();
    return;
}

template <int nComps>
void cudaKernels::fvmLaplacianUncorrectedBoundary
(
    const int            beginFace,
    const int            endFace,
    const int *    const owners,
    const double * const gamma,
    const double * const faceAreas,
    const double * const deltaCoeffs,
    const double * const gradientInternalCoeffs,
    const double * const gradientBoundaryCoeffs,
          double * const internalCoeffs,
          double * const diag,
          double * const source
)
{
    int numBlocks = (endFace - beginFace + 1) / NUM_THREADS_PER_BLOCK + 1;
    cudaFvmLaplacianUncorrectedBoundary<nComps><<<numBlocks, NUM_THREADS_PER_BLOCK>>>
    (
        beginFace,
        endFace,
        owners,
        gamma,
        faceAreas,
        deltaCoeffs,
        gradientInternalCoeffs,
        gradientBoundaryCoeffs,
	internalCoeffs,
        diag,
        source
    );
    CHECK_LAST_CUDA_ERROR();
    return;
}

// ************************************************************************* //
// Explicit instantation

template void cudaKernels::fvmLaplacianUncorrectedBoundary<1>
(
    const int            beginFace,
    const int            endFace,
    const int *    const owners,
    const double * const gamma,
    const double * const faceAreas,
    const double * const deltaCoeffs,
    const double * const gradientInternalCoeffs,
    const double * const gradientBoundaryCoeffs,
          double * const internalCoeffs,
          double * const diag,
          double * const source
);

template void cudaKernels::fvmLaplacianUncorrectedBoundary<3>
(
    const int            beginFace,
    const int            endFace,
    const int *    const owners,
    const double * const gamma,
    const double * const faceAreas,
    const double * const deltaCoeffs,
    const double * const gradientInternalCoeffs,
    const double * const gradientBoundaryCoeffs,
          double * const internalCoeffs,
          double * const diag,
          double * const source
);

template __global__ void cudaFvmLaplacianUncorrectedBoundary<1>
(
    const int            beginFace,
    const int            endFace,
    const int *    const owners,
    const double * const gamma,
    const double * const faceAreas,
    const double * const deltaCoeffs,
    const double * const gradientInternalCoeffs,
    const double * const gradientBoundaryCoeffs,
          double * const internalCoeffs,
          double * const diag,
          double * const source
);

template __global__ void cudaFvmLaplacianUncorrectedBoundary<3>
(
    const int            beginFace,
    const int            endFace,
    const int *    const owners,
    const double * const gamma,
    const double * const faceAreas,
    const double * const deltaCoeffs,
    const double * const gradientInternalCoeffs,
    const double * const gradientBoundaryCoeffs,
          double * const internalCoeffs,
          double * const diag,
          double * const source
);

// ************************************************************************* //
#endif

// ************************************************************************* //

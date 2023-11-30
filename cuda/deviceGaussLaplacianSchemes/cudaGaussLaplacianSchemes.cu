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
void fvmLaplacianUncorrected_internalCells_kernel
(
    const int            nInternalFaces,
    const int *    const owners,
    const int *    const neighs,
    const double * const gamma,
    const double * const faceAreas,
    const double * const deltaCoeffs,
          double *       diag,
          double *       lower,
          double *       upper
)
{
    int iFace = blockIdx.x * blockDim.x + threadIdx.x;
    if (iFace < nInternalFaces)
    {
        // Get the indices of the previous and the next cell
        int iOwn = owners[iFace];
        int iNgh = neighs[iFace];

        // Compute contribution
        double gammaMagSfDeltaCoeffs = gamma[iFace]*faceAreas[iFace] * deltaCoeffs[iFace];

        // Assembly contributions
        lower[iFace] += gammaMagSfDeltaCoeffs;
        upper[iFace] += gammaMagSfDeltaCoeffs;
        atomicAdd(&diag[iOwn], -gammaMagSfDeltaCoeffs);
        atomicAdd(&diag[iNgh], -gammaMagSfDeltaCoeffs);

    // printf("iface %d, gamma %f, area %f, ccDist %f, lower %f, upper %f\n",
    //    iFace, gamma[iFace], faceAreas[iFace], ccDists[iFace], lower[iFace], upper[iFace]);
    }
    return;
}

template <int nComps>
__global__
void fvmLaplacianUncorrected_boundaryCells_kernel
(
    const int            beginFace,
    const int            endFace,
    const int *    const owners,
    const double * const gamma,
    const double * const faceAreas,
    const double * const deltaCoeffs,
    const double * const gradientInternalCoeffs,
    const double * const gradientBoundaryCoeffs,
          double *       diag,
          double *       source
)
{
    int iLocFace = blockIdx.x * blockDim.x + threadIdx.x;
    int iFace = beginFace + iLocFace;
    if (iFace < endFace)
    {
        // Extract indices
        int iOwner = owners[iFace];

        double gammaMagSf = gamma[iLocFace]*faceAreas[iFace] * deltaCoeffs[iLocFace];

        for(int iComp=0; iComp<nComps; ++iComp)
        {
	    // Error: a single matrix cannot be used with vector fields
            diag[iOwner] -= gammaMagSf*gradientInternalCoeffs[iComp + iLocFace*nComps];
            source[iComp + iOwner*nComps] -= gammaMagSf*gradientBoundaryCoeffs[iComp + iLocFace*nComps];
        }

    // printf("iLocFace %d, gamma %f, faceArea %f, cfDist %f, gradInternal %f, gradientBoundary %f \n", iLocFace, gamma[iLocFace], faceAreas[iFace],
    //    cfDists[iFace], gradientInternalCoeffs[iLocFace], gradientBoundaryCoeffs[iLocFace]);
    }

    return;
}

// * * * * * * * * * * * * * *  Wrapper functions * * * * * * * * * * * * * * //

void cudaKernels::fvmLaplacianUncorrected_internalCells
(
    const int            nInternalFaces,
    const int *    const owners,
    const int *    const neighs,
    const double * const gamma,
    const double * const faceAreas,
    const double * const deltaCoeffs,
          double *       diag,
          double *       lower,
          double *       upper
)
{
    int numBlocks       = nInternalFaces / NUM_THREADS_PER_BLOCK + 1;
    fvmLaplacianUncorrected_internalCells_kernel<<<numBlocks, NUM_THREADS_PER_BLOCK>>>
    (
        nInternalFaces,
        owners,
        neighs,
        gamma,
        faceAreas,
        deltaCoeffs,
        diag,
        lower,
        upper
    );
    CHECK_LAST_CUDA_ERROR();
    return;
}

template <int nComps>
void cudaKernels::fvmLaplacianUncorrected_boundaryCells
(
    const int            beginFace,
    const int            endFace,
    const int *    const owners,
    const double * const gamma,
    const double * const faceAreas,
    const double * const deltaCoeffs,
    const double * const gradientInternalCoeffs,
    const double * const gradientBoundaryCoeffs,
          double *       diag,
          double *       source
)
{
    int numBlocks = (endFace - beginFace + 1) / NUM_THREADS_PER_BLOCK + 1;
    fvmLaplacianUncorrected_boundaryCells_kernel<nComps><<<numBlocks, NUM_THREADS_PER_BLOCK>>>
    (
        beginFace,
        endFace,
        owners,
        gamma,
        faceAreas,
        deltaCoeffs,
        gradientInternalCoeffs,
        gradientBoundaryCoeffs,
        diag,
        source
    );
    CHECK_LAST_CUDA_ERROR();
    return;
}

// ************************************************************************* //
// Explicit instantation

template void cudaKernels::fvmLaplacianUncorrected_boundaryCells<1>
(
    const int            beginFace,
    const int            endFace,
    const int *    const owners,
    const double * const gamma,
    const double * const faceAreas,
    const double * const deltaCoeffs,
    const double * const gradientInternalCoeffs,
    const double * const gradientBoundaryCoeffs,
          double *       diag,
          double *       source
);

template void cudaKernels::fvmLaplacianUncorrected_boundaryCells<3>
(
    const int            beginFace,
    const int            endFace,
    const int *    const owners,
    const double * const gamma,
    const double * const faceAreas,
    const double * const deltaCoeffs,
    const double * const gradientInternalCoeffs,
    const double * const gradientBoundaryCoeffs,
          double *       diag,
          double *       source
);

template __global__ void fvmLaplacianUncorrected_boundaryCells_kernel<1>
(
    const int            beginFace,
    const int            endFace,
    const int *    const owners,
    const double * const gamma,
    const double * const faceAreas,
    const double * const deltaCoeffs,
    const double * const gradientInternalCoeffs,
    const double * const gradientBoundaryCoeffs,
          double *       diag,
          double *       source
);

template __global__ void fvmLaplacianUncorrected_boundaryCells_kernel<3>
(
    const int            beginFace,
    const int            endFace,
    const int *    const owners,
    const double * const gamma,
    const double * const faceAreas,
    const double * const deltaCoeffs,
    const double * const gradientInternalCoeffs,
    const double * const gradientBoundaryCoeffs,
          double *       diag,
          double *       source
);

// ************************************************************************* //
#endif

// ************************************************************************* //

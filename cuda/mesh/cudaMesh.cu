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

#include "cudaMesh.cuh"
#include <cstdio>

// * * * * * * * * * * * * * * * * CUDA Kernels  * * * * * * * * * * * * * * //

__global__
void meshComputeDistances_internalCells_kernel
(
    const int            nInternalFaces,
    const int    * const owners,
    const int    * const neighs,
    const double * const Cf,
    const double * const C,
          double * const cellCentreDist,
          double * const ownerFaceDist,
          double * const neighFaceDist,
          double * const interpCoeffs
)
{
    // Computation
    int iFace = blockIdx.x * blockDim.x + threadIdx.x;
    if (iFace < nInternalFaces)
    {
        // Extract indices
        int iOwner = owners[iFace];
        int iNeigh = neighs[iFace];

        // Compute distance along x direction
        double xofDist = Cf[3*iFace  + 0] - C[3*iOwner + 0];
        double xnfDist = Cf[3*iFace  + 0] - C[3*iNeigh + 0];
        double xccDist = C[3*iOwner + 0] - C[3*iNeigh + 0];

        // Compute distance along y direction
        double yofDist = Cf[3*iFace  + 1] - C[3*iOwner + 1];
        double ynfDist = Cf[3*iFace  + 1] - C[3*iNeigh + 1];
        double yccDist = C[3*iOwner + 1] - C[3*iNeigh + 1];

        // Compute distance along z direction
        double zofDist = Cf[3*iFace  + 2] - C[3*iOwner + 2];
        double znfDist = Cf[3*iFace  + 2] - C[3*iNeigh + 2];
        double zccDist = C[3*iOwner + 2] - C[3*iNeigh + 2];

        // Store the distance
        ownerFaceDist[iFace]  = sqrt(xofDist*xofDist + yofDist*yofDist + zofDist*zofDist);
        neighFaceDist[iFace]  = sqrt(xnfDist*xnfDist + ynfDist*ynfDist + znfDist*znfDist);
        cellCentreDist[iFace] = sqrt(xccDist*xccDist + yccDist*yccDist + zccDist*zccDist);
        interpCoeffs[iFace]   = neighFaceDist[iFace] / (neighFaceDist[iFace] + ownerFaceDist[iFace]);
    }

    return;
}

__global__
void meshComputeDistances_boundaryCells_kernel
(
    const int            beginFace,
    const int            endFace,
    const int    * const owners,
    const double * const Cf,
    const double * const C,
          double * const ownerFaceDist
)
{
    // Computation
    int iFace = beginFace + blockIdx.x * blockDim.x + threadIdx.x;
    if (iFace <= endFace)
    {
        // Extract indices
        int iOwner = owners[iFace];

        // Compute distance component by component
        double xofDist = Cf[3*iFace  + 0] - C[3*iOwner + 0];
        double yofDist = Cf[3*iFace  + 1] - C[3*iOwner + 1];
        double zofDist = Cf[3*iFace  + 2] - C[3*iOwner + 2];

        // Store the distances
        ownerFaceDist[iFace]  = sqrt(xofDist*xofDist + yofDist*yofDist + zofDist*zofDist);
    }

    return;
}

__global__
void meshComputeFaceAreas_internalCells_kernel
(
    const int            nInternalFaces,
    const double * const Sf,
          double * const magSf
)
{
    // Computation
    int iFace = blockIdx.x * blockDim.x + threadIdx.x;
    if (iFace < nInternalFaces)
    {
        magSf[iFace] = sqrt(Sf[3 * iFace]     * Sf[3 * iFace]     +
                                   Sf[3 * iFace + 1] * Sf[3 * iFace + 1] +
                                   Sf[3 * iFace + 2] * Sf[3 * iFace + 2]);
    }

    return;
}

__global__
void meshComputeFaceAreas_boundaryCells_kernel
(
    const int            beginFace,
    const int            endFace,
    const double * const Sf,
          double * const magSf
)
{
    int iFace = beginFace + blockIdx.x * blockDim.x + threadIdx.x;
    if (iFace <= endFace)
    {
        magSf[iFace] = sqrt(Sf[3 * iFace]     * Sf[3 * iFace]     +
                                   Sf[3 * iFace + 1] * Sf[3 * iFace + 1] +
                                   Sf[3 * iFace + 2] * Sf[3 * iFace + 2]);;
    }

    return;
}

// * * * * * * * * * * * * * *  Wrapper functions * * * * * * * * * * * * * * //

void cudaKernels::meshComputeDistances_internalCells
(
    const int            nInternalFaces,
    const int    * const owners,
    const int    * const neighs,
    const double * const Cf,
    const double * const C,
          double * const cellCentreDist,
          double * const ownerFaceDist,
          double * const neighFaceDist,
          double * const interpCoeffs
)
{
    int numBlocks       = nInternalFaces / NUM_THREADS_PER_BLOCK + 1;
    meshComputeDistances_internalCells_kernel<<<numBlocks, NUM_THREADS_PER_BLOCK>>>
    (
        nInternalFaces,
        owners,
        neighs,
        Cf,
        C,
        cellCentreDist,
        ownerFaceDist,
        neighFaceDist,
        interpCoeffs
    );
    CHECK_LAST_CUDA_ERROR();
    return;
}

void cudaKernels::meshComputeDistances_boundaryCells
(
    const int            beginFace,
    const int            endFace,
    const int    * const owners,
    const double * const Cf,
    const double * const C,
          double * const ownerFaceDist
)
{
    int numBlocks       = (endFace - beginFace + 1) / NUM_THREADS_PER_BLOCK + 1;
    meshComputeDistances_boundaryCells_kernel<<<numBlocks, NUM_THREADS_PER_BLOCK>>>
    (
        beginFace,
        endFace,
        owners,
        Cf,
        C,
        ownerFaceDist
    );
    CHECK_LAST_CUDA_ERROR();
    return;
}

void cudaKernels::meshComputeFaceAreas_internalCells
(
    const int            nInternalFaces,
    const double * const Sf,
          double * const magSf
)
{
    int numBlocks       = nInternalFaces / NUM_THREADS_PER_BLOCK + 1;
    meshComputeFaceAreas_internalCells_kernel<<<numBlocks, NUM_THREADS_PER_BLOCK>>>
    (
        nInternalFaces,
        Sf,
        magSf
    );
    CHECK_LAST_CUDA_ERROR();
    return;
}

void cudaKernels::meshComputeFaceAreas_boundaryCells
(
    const int            beginFace,
    const int            endFace,
    const double * const Sf,
          double * const magSf
)
{
    int numBlocks       = (endFace - beginFace + 1) / NUM_THREADS_PER_BLOCK + 1;
    meshComputeFaceAreas_boundaryCells_kernel<<<numBlocks, NUM_THREADS_PER_BLOCK>>>
    (
        beginFace,
        endFace,
        Sf,
        magSf
    );
    CHECK_LAST_CUDA_ERROR();
    return;
}

// ************************************************************************* //
#endif

// ************************************************************************* //

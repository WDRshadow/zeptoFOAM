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

#include "cudaKernels_deviceMesh.cuh"
#include "stdio.h"

// * * * * * * * * * * * * * * * * CUDA Kernels  * * * * * * * * * * * * * * //

__global__
void meshComputeDistances_internalCells_kernel
(
    const int            nInternalFaces,
    const int    * const owners,
    const int    * const neighs,
    const double * const faceCentres,
    const double * const cellCentres,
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
        double xofDist = faceCentres[3*iFace  + 0] - cellCentres[3*iOwner + 0];
        double xnfDist = faceCentres[3*iFace  + 0] - cellCentres[3*iNeigh + 0];
        double xccDist = cellCentres[3*iOwner + 0] - cellCentres[3*iNeigh + 0];

        // Compute distance along y direction
        double yofDist = faceCentres[3*iFace  + 1] - cellCentres[3*iOwner + 1];
        double ynfDist = faceCentres[3*iFace  + 1] - cellCentres[3*iNeigh + 1];
        double yccDist = cellCentres[3*iOwner + 1] - cellCentres[3*iNeigh + 1];

        // Compute distance along z direction
        double zofDist = faceCentres[3*iFace  + 2] - cellCentres[3*iOwner + 2];
        double znfDist = faceCentres[3*iFace  + 2] - cellCentres[3*iNeigh + 2];
        double zccDist = cellCentres[3*iOwner + 2] - cellCentres[3*iNeigh + 2];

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
    const double * const faceCentres,
    const double * const cellCentres,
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
        double xofDist = faceCentres[3*iFace  + 0] - cellCentres[3*iOwner + 0];
        double yofDist = faceCentres[3*iFace  + 1] - cellCentres[3*iOwner + 1];
        double zofDist = faceCentres[3*iFace  + 2] - cellCentres[3*iOwner + 2];

        // Store the distances
        ownerFaceDist[iFace]  = sqrt(xofDist*xofDist + yofDist*yofDist + zofDist*zofDist);
    }

    return;
}

__global__
void meshComputeFaceAreas_internalCells_kernel
(
    const int            nInternalFaces,
    const double * const faceAreaVectors,
          double * const faceSurfArea
)
{
    // Computation
    int iFace = blockIdx.x * blockDim.x + threadIdx.x;
    if (iFace < nInternalFaces)
    {
        faceSurfArea[iFace] = sqrt(faceAreaVectors[3 * iFace]     * faceAreaVectors[3 * iFace]     +
                                   faceAreaVectors[3 * iFace + 1] * faceAreaVectors[3 * iFace + 1] +
                                   faceAreaVectors[3 * iFace + 2] * faceAreaVectors[3 * iFace + 2]);
    }

    return;
}

__global__
void meshComputeFaceAreas_boundaryCells_kernel
(
    const int            beginFace,
    const int            endFace,
    const double * const faceAreaVectors,
          double * const faceSurfArea
)
{
    int iFace = beginFace + blockIdx.x * blockDim.x + threadIdx.x;
    if (iFace <= endFace)
    {
        faceSurfArea[iFace] = sqrt(faceAreaVectors[3 * iFace]     * faceAreaVectors[3 * iFace]     +
                                   faceAreaVectors[3 * iFace + 1] * faceAreaVectors[3 * iFace + 1] +
                                   faceAreaVectors[3 * iFace + 2] * faceAreaVectors[3 * iFace + 2]);;
    }

    return;
}

// * * * * * * * * * * * * * *  Wrapper functions * * * * * * * * * * * * * * //

void cudaKernels::meshComputeDistances_internalCells
(
    const int            nInternalFaces,
    const int    * const owners,
    const int    * const neighs,
    const double * const faceCentres,
    const double * const cellCentres,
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
        faceCentres,
        cellCentres,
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
    const double * const faceCentres,
    const double * const cellCentres,
          double * const ownerFaceDist
)
{
    int numBlocks       = (endFace - beginFace + 1) / NUM_THREADS_PER_BLOCK + 1;
    meshComputeDistances_boundaryCells_kernel<<<numBlocks, NUM_THREADS_PER_BLOCK>>>
    (
        beginFace,
        endFace,
        owners,
        faceCentres,
        cellCentres,
        ownerFaceDist
    );
    CHECK_LAST_CUDA_ERROR();
    return;
}

void cudaKernels::meshComputeFaceAreas_internalCells
(
    const int            nInternalFaces,
    const double * const faceAreaVectors,
          double * const faceSurfArea
)
{
    int numBlocks       = nInternalFaces / NUM_THREADS_PER_BLOCK + 1;
    meshComputeFaceAreas_internalCells_kernel<<<numBlocks, NUM_THREADS_PER_BLOCK>>>
    (
        nInternalFaces,
        faceAreaVectors,
        faceSurfArea
    );
    CHECK_LAST_CUDA_ERROR();
    return;
}

void cudaKernels::meshComputeFaceAreas_boundaryCells
(
    const int            beginFace,
    const int            endFace,
    const double * const faceAreaVectors,
          double * const faceSurfArea
)
{
    int numBlocks       = (endFace - beginFace + 1) / NUM_THREADS_PER_BLOCK + 1;
    meshComputeFaceAreas_boundaryCells_kernel<<<numBlocks, NUM_THREADS_PER_BLOCK>>>
    (
        beginFace,
        endFace,
        faceAreaVectors,
        faceSurfArea
    );
    CHECK_LAST_CUDA_ERROR();
    return;
}

// ************************************************************************* //
#endif

// ************************************************************************* //

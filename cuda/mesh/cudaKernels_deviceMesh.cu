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

#include "cudaKernels_deviceMesh.cuh"
#include "stdio.h"

#ifdef have_cuda
// ************************************************************************* //

__global__
void meshComputeDistances_internalCells_kernel
(
    const int            nInternalFaces,
    const int    * const owner,
    const int    * const neigh,
    const double * const faceCenters,
    const double * const cellCenters,
          double * const ccDist,
          double * const ofDist,
          double * const nfDist,
          double * const cfInterp
)
{
    // Computation
    int iFace = blockIdx.x * blockDim.x + threadIdx.x;
    if (iFace < nInternalFaces)
    {
        // Extract indices
        int iOwn = owner[iFace];
        int iNeigh = neigh[iFace];

        // Compute distance component by component
        double xofDist = faceCenters[3*iFace + 0] - cellCenters[3*iOwn + 0];
        double xnfDist = faceCenters[3*iFace + 0] - cellCenters[3*iNeigh + 0];
        double xccDist = cellCenters[3*iOwn + 0] - cellCenters[3*iNeigh + 0];

        double yofDist = faceCenters[3*iFace + 1] - cellCenters[3*iOwn + 1];
        double ynfDist = faceCenters[3*iFace + 1] - cellCenters[3*iNeigh + 1];
        double yccDist = cellCenters[3*iOwn + 1] - cellCenters[3*iNeigh + 1];

        double zofDist = faceCenters[3*iFace + 2] - cellCenters[3*iOwn + 2];
        double znfDist = faceCenters[3*iFace + 2] - cellCenters[3*iNeigh + 2];
        double zccDist = cellCenters[3*iOwn + 2] - cellCenters[3*iNeigh + 2];

        // Store the distances
        ofDist[iFace] = sqrt(xofDist*xofDist + yofDist*yofDist + zofDist*zofDist);
        nfDist[iFace] = sqrt(xnfDist*xnfDist + ynfDist*ynfDist + znfDist*znfDist);
        ccDist[iFace] = sqrt(xccDist*xccDist + yccDist*yccDist + zccDist*zccDist);
        cfInterp[iFace] = nfDist[iFace] / (nfDist[iFace] + ofDist[iFace]);
        // printf("At face %d: ofDist = %15.8f, nfDist = %15.8f, ccDist = %15.8f, cfInterp = %15.8f\n", 
        //         iFace, ofDist[iFace], nfDist[iFace], ccDist[iFace], cfInterp[iFace]);
    }

    return;
}

void cudaKernels::meshComputeDistances_internalCells
(
    const int            nInternalFaces,
    const int    * const owner,
    const int    * const neigh,
    const double * const faceCenters,
    const double * const cellCenters,
          double * const ccDist,
          double * const ofDist,
          double * const nfDist,
          double * const cfInterp
)
{
    int numBlocks       = nInternalFaces / NUM_THREADS_PER_BLOCK + 1;
    meshComputeDistances_internalCells_kernel<<<numBlocks, NUM_THREADS_PER_BLOCK>>>
    (
        nInternalFaces,
        owner,
        neigh,
        faceCenters,
        cellCenters,
        ccDist,
        ofDist,
        nfDist,
        cfInterp
    );
    CHECK_LAST_CUDA_ERROR();
}

// ************************************************************************* //
#endif

// ************************************************************************* //

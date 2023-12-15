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
void cudaMeshComputeDistancesInternal
(
    const int            nInternalFaces,
    const int    * const owners,
    const int    * const neighs,
    const double * const Cf,
    const double * const C,
          double * const cellCentreDist,
          double * const ownerFaceDist,
          double * const neighFaceDist
)
{
    // Computation
    int facei = blockIdx.x * blockDim.x + threadIdx.x;
    if (facei < nInternalFaces)
    {
        // Extract indices
        int own = owners[facei];
        int nei = neighs[facei];

        // Compute distance along x direction
        double xofDist = Cf[3*facei  + 0] - C[3*own + 0];
        double xnfDist = Cf[3*facei  + 0] - C[3*nei + 0];
        double xccDist = C[3*own + 0] - C[3*nei + 0];

        // Compute distance along y direction
        double yofDist = Cf[3*facei  + 1] - C[3*own + 1];
        double ynfDist = Cf[3*facei  + 1] - C[3*nei + 1];
        double yccDist = C[3*own + 1] - C[3*nei + 1];

        // Compute distance along z direction
        double zofDist = Cf[3*facei  + 2] - C[3*own + 2];
        double znfDist = Cf[3*facei  + 2] - C[3*nei + 2];
        double zccDist = C[3*own + 2] - C[3*nei + 2];

        // Store the distance
        ownerFaceDist[facei]  = sqrt(xofDist*xofDist + yofDist*yofDist + zofDist*zofDist);
        neighFaceDist[facei]  = sqrt(xnfDist*xnfDist + ynfDist*ynfDist + znfDist*znfDist);
        cellCentreDist[facei] = sqrt(xccDist*xccDist + yccDist*yccDist + zccDist*zccDist);
    }

    return;
}

__global__
void cudaMeshComputeDistancesBoundary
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
    int facei = beginFace + blockIdx.x * blockDim.x + threadIdx.x;
    if (facei <= endFace)
    {
        // Extract indices
        int own = owners[facei];

        // Compute distance component by component
        double xofDist = Cf[3*facei + 0] - C[3*own + 0];
        double yofDist = Cf[3*facei + 1] - C[3*own + 1];
        double zofDist = Cf[3*facei + 2] - C[3*own + 2];

        // Store the distances
        ownerFaceDist[facei]  = sqrt(xofDist*xofDist + yofDist*yofDist + zofDist*zofDist);
    }

    return;
}

__global__
void cudaMeshComputeFaceAreasInternal
(
    const int            nInternalFaces,
    const double * const Sf,
          double * const magSf
)
{
    // Computation
    int facei = blockIdx.x * blockDim.x + threadIdx.x;
    if (facei < nInternalFaces)
    {
        magSf[facei] = sqrt(Sf[3*facei + 0]*Sf[3*facei + 0] +
                            Sf[3*facei + 1]*Sf[3*facei + 1] +
                            Sf[3*facei + 2]*Sf[3*facei + 2]);
    }

    return;
}

__global__
void cudaMeshComputeFaceAreasBoundary
(
    const int            beginFace,
    const int            endFace,
    const double * const Sf,
          double * const magSf
)
{
    int facei = beginFace + blockIdx.x * blockDim.x + threadIdx.x;
    if (facei <= endFace)
    {
        magSf[facei] = sqrt(Sf[3*facei + 0]*Sf[3*facei + 0] +
                            Sf[3*facei + 1]*Sf[3*facei + 1] +
                            Sf[3*facei + 2]*Sf[3*facei + 2]);;
    }

    return;
}

// * * * * * * * * * * * * * *  Wrapper functions * * * * * * * * * * * * * * //

void cudaKernels::meshComputeDistancesInternal
(
    const int            nInternalFaces,
    const int    * const owners,
    const int    * const neighs,
    const double * const Cf,
    const double * const C,
          double * const cellCentreDist,
          double * const ownerFaceDist,
          double * const neighFaceDist
)
{
    int numBlocks       = nInternalFaces / NUM_THREADS_PER_BLOCK + 1;
    cudaMeshComputeDistancesInternal<<<numBlocks, NUM_THREADS_PER_BLOCK>>>
    (
        nInternalFaces,
        owners,
        neighs,
        Cf,
        C,
        cellCentreDist,
        ownerFaceDist,
        neighFaceDist
    );
    CHECK_LAST_CUDA_ERROR();
    return;
}

void cudaKernels::meshComputeDistancesBoundary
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
    cudaMeshComputeDistancesBoundary<<<numBlocks, NUM_THREADS_PER_BLOCK>>>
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

void cudaKernels::meshComputeFaceAreasInternal
(
    const int            nInternalFaces,
    const double * const Sf,
          double * const magSf
)
{
    int numBlocks       = nInternalFaces / NUM_THREADS_PER_BLOCK + 1;
    cudaMeshComputeFaceAreasInternal<<<numBlocks, NUM_THREADS_PER_BLOCK>>>
    (
        nInternalFaces,
        Sf,
        magSf
    );
    CHECK_LAST_CUDA_ERROR();
    return;
}

void cudaKernels::meshComputeFaceAreasBoundary
(
    const int            beginFace,
    const int            endFace,
    const double * const Sf,
          double * const magSf
)
{
    int numBlocks       = (endFace - beginFace + 1) / NUM_THREADS_PER_BLOCK + 1;
    cudaMeshComputeFaceAreasBoundary<<<numBlocks, NUM_THREADS_PER_BLOCK>>>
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

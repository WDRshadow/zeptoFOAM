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

#include "global.cuh"
#include "cudalduMatrix.cuh"

// * * * * * * * * * * * * * * * * CUDA Kernels  * * * * * * * * * * * * * * //

__global__
void cudaComputeAmulDiag
(
    const int nCells,
    const double * const diag,
    const double * const psi,
    double * const Apsi
)
{
    int iCell = blockIdx.x * blockDim.x + threadIdx.x;
    if (iCell < nCells)
    {
        Apsi[iCell] = diag[iCell]*psi[iCell];
    }
}

__global__
void cudaComputeAmulOffDiag
(
    const int nInternalFaces,
    const int * const owner,
    const int * const neighbour,
    const double * const upper,
    const double * const lower,
    const double * const psi,
    double * const Apsi
)
{
    int iFace = blockIdx.x * blockDim.x + threadIdx.x;
    if (iFace < nInternalFaces)
    {
        int iOwner = owner[iFace];
        int iNeigh = neighbour[iFace];
        atomicAdd(&Apsi[iOwner], upper[iFace]*psi[iNeigh]);
        atomicAdd(&Apsi[iNeigh], lower[iFace]*psi[iOwner]);
    }
}

__global__
void cudaComputeSumADiag
(
    const int nCells,
    const double * const diag,
    double * const sumA
)
{
    int iCell = blockIdx.x * blockDim.x + threadIdx.x;
    if (iCell < nCells)
    {
        sumA[iCell] = diag[iCell];
    }
}

__global__
void cudaComputeSumAOffDiag
(
    const int nInternalFaces,
    const int * const owner,
    const int * const neighbour,
    const double * const upper,
    const double * const lower,
    double * const sumA
)
{
    int iFace = blockIdx.x * blockDim.x + threadIdx.x;
    if (iFace < nInternalFaces)
    {
        int iOwner = owner[iFace];
        int iNeigh = neighbour[iFace];
        atomicAdd(&sumA[iOwner], upper[iFace]);
        atomicAdd(&sumA[iNeigh], lower[iFace]);
    }
}

__global__
void cudaComputeNormFactor
(
    const int size,
    const double * const Apsi,
    const double * const avgPsiSumA,
    const double * const source,
    double * const normFactor
)
{
    __shared__ double temp[NUM_THREADS_PER_BLOCK];
    int iCell    = blockIdx.x * blockDim.x + threadIdx.x;
    int iCellLoc = threadIdx.x;
    if (iCell < size)
    {
        temp[iCellLoc] =  std::abs(Apsi[iCell]   - avgPsiSumA[iCell]) +
                          std::abs(source[iCell] - avgPsiSumA[iCell]);

        __syncthreads();

        if (iCellLoc == 0)
        {
            double sum = 0;
            for (int iThread = 0; iThread < NUM_THREADS_PER_BLOCK; ++iThread)
            {
                sum += temp[iThread];
            }
            atomicAdd(normFactor, sum);
        }
    }
}

// * * * * * * * * * * * * * *  Wrapper functions * * * * * * * * * * * * * * //

void cudaKernels::computeAmul
(
    const int nCells,
    const int nInternalFaces,
    const int * const owner,
    const int * const neighbour,
    const double * const diag,
    const double * const upper,
    const double * const lower,
    const double * const psi,
    double * const Apsi
)
{
    int numBlocks = nCells / NUM_THREADS_PER_BLOCK + 1;
    cudaComputeAmulDiag<<<numBlocks, NUM_THREADS_PER_BLOCK>>>
    (
        nCells,
        diag,
        psi,
        Apsi
    );
    cudaDeviceSynchronize();
    numBlocks = nInternalFaces / NUM_THREADS_PER_BLOCK + 1;
    cudaComputeAmulOffDiag<<<numBlocks, NUM_THREADS_PER_BLOCK>>>
    (
        nInternalFaces,
        owner,
        neighbour,
        upper,
        lower,
        psi,
        Apsi
    );

    return;
}

void cudaKernels::computeSumA
(
    const int nCells,
    const int nInternalFaces,
    const int * const owner,
    const int * const neighbour,
    const double * const diag,
    const double * const upper,
    const double * const lower,
    double * const sumA
)
{

    int numBlocks = nCells / NUM_THREADS_PER_BLOCK + 1;
    cudaComputeSumADiag<<<numBlocks, NUM_THREADS_PER_BLOCK>>>
    (
        nCells,
        diag,
        sumA
    );
    cudaDeviceSynchronize();
    numBlocks = nInternalFaces / NUM_THREADS_PER_BLOCK + 1;
    cudaComputeSumAOffDiag<<<numBlocks, NUM_THREADS_PER_BLOCK>>>
    (
        nInternalFaces,
        owner,
        neighbour,
        upper,
        lower,
        sumA
    );

    return;
}

void cudaKernels::computeNormFactor
(
    const int size,
    const double * const Apsi,
    const double * const avgPsiSumA,
    const double * const source,
    double * const normFactor
)
{
    int numBlocks = size / NUM_THREADS_PER_BLOCK + 1;
    cudaComputeNormFactor<<<numBlocks, NUM_THREADS_PER_BLOCK>>>
    (
        size,
        Apsi,
        avgPsiSumA,
        source,
        normFactor
    );
    return;
}

// ************************************************************************* //
// Explicit instantation


// ************************************************************************* //
#endif

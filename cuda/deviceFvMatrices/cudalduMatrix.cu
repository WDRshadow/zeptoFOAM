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
    int celli = blockIdx.x * blockDim.x + threadIdx.x;
    if (celli < nCells)
    {
        Apsi[celli] = diag[celli]*psi[celli];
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
    int facei = blockIdx.x * blockDim.x + threadIdx.x;
    if (facei < nInternalFaces)
    {
        int own = owner[facei];
        int nei = neighbour[facei];
        atomicAdd(&Apsi[own], upper[facei]*psi[nei]);
        atomicAdd(&Apsi[nei], lower[facei]*psi[own]);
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
    int celli = blockIdx.x * blockDim.x + threadIdx.x;
    if (celli < nCells)
    {
        sumA[celli] = diag[celli];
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
    int facei = blockIdx.x * blockDim.x + threadIdx.x;
    if (facei < nInternalFaces)
    {
        int own = owner[facei];
        int nei = neighbour[facei];
        atomicAdd(&sumA[own], upper[facei]);
        atomicAdd(&sumA[nei], lower[facei]);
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
    int celli    = blockIdx.x * blockDim.x + threadIdx.x;
    int celliLoc = threadIdx.x;
    temp[celliLoc] = 0.0;
    if (celli < size)
    {
        temp[celliLoc] =  std::abs(Apsi[celli]   - avgPsiSumA[celli]) +
                          std::abs(source[celli] - avgPsiSumA[celli]);

        __syncthreads();

        if (celliLoc == 0)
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

__global__
void cudaAddToInternalField
(
    const int beginFace,
    const int endFace,
    const int * const owners,
    const double * const internalCoeffs,
          double * const diag
)
{
    int iLocFace = blockIdx.x * blockDim.x + threadIdx.x;
    int facei = beginFace + iLocFace;
    if (facei < endFace)
    {
        // Extract indices
        int own = owners[facei];

        atomicAdd(&diag[own], internalCoeffs[iLocFace]);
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
    CHECK_LAST_CUDA_ERROR();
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
    CHECK_LAST_CUDA_ERROR();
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
    CHECK_LAST_CUDA_ERROR();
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
    CHECK_LAST_CUDA_ERROR();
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
    CHECK_LAST_CUDA_ERROR();
    return;
}

void cudaKernels::addToInternalField
(
    const int beginFace,
    const int endFace,
    const int * const owners,
    const double * const internalCoeffs,
          double * const diag
)
{
    int numBlocks = (endFace - beginFace + 1) / NUM_THREADS_PER_BLOCK + 1;
    cudaAddToInternalField<<<numBlocks, NUM_THREADS_PER_BLOCK>>>
    (
        beginFace,
        endFace,
        owners,
        internalCoeffs,
        diag
    );
    CHECK_LAST_CUDA_ERROR();
    return;
}

// ************************************************************************* //
// Explicit instantation


// ************************************************************************* //
#endif

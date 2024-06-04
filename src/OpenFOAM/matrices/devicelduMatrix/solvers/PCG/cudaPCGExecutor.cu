/*---------------------------------------------------------------------------*\
-------------------------------------------------------------------------------
    Copyright (C) 2023-2024 CINECA
    Copyright (C) 2011 OpenFOAM Foundation
    Copyright (C) 2019 OpenCFD Ltd.
-------------------------------------------------------------------------------
License
    This file is part of zeptoFOAM.

    zeptoFOAM is free software: you can redistribute it and/or modify
    it under the terms of the GNU General Public License as published by
    the Free Software Foundation, either version 3 of the License, or
    (at your option) any later version.

    zeptoFOAM is distributed in the hope that it will be useful, but
    WITHOUT ANY WARRANTY; without even the implied warranty of MERCHANTABILITY
    or FITNESS FOR A PARTICULAR PURPOSE.  See the GNU General Public License
    for more details.

    You should have received a copy of the GNU General Public License
    along with zeptoFOAM.
    If not, see <http://www.gnu.org/licenses/>.

\*---------------------------------------------------------------------------*/

#include "cudaPCGExecutor.H"
#include "cudaError.H"

// * * * * * * * * * * * * * * * * CUDA Kernels  * * * * * * * * * * * * * * //

__global__
void cudaAypxLoop
(
    const int nCells,
    const double beta,
    const double * const __restrict__ wAPtr,
    double * const __restrict__ pAPtr
)
{
    const int idx = blockIdx.x * blockDim.x + threadIdx.x;
    const int stride = gridDim.x * blockDim.x;
    for(int celli = idx; celli < nCells; celli += stride)

    {
        pAPtr[celli] *= beta;
        pAPtr[celli] += wAPtr[celli];
    }
    return;
}


__global__
void cudaAxpyLoop
(
    const int nCells,
    const double alpha,
    const double * const __restrict__ pAPtr,
    const double * const __restrict__ wAPtr,
    double * const __restrict__ psiPtr,
    double * const __restrict__ rAPtr
)
{
    const int idx = blockIdx.x * blockDim.x + threadIdx.x;
    const int stride = gridDim.x * blockDim.x;
    for(int celli = idx; celli < nCells; celli += stride)

    {
        psiPtr[celli] += alpha*pAPtr[celli];
        rAPtr[celli] -= alpha*wAPtr[celli];
    }
    return;
}

// * * * * * * * * * * * * Public Member Functions * * * * * * * * * * * * * //

void Foam::cudaPCGExecutor::aypxLoop
(
    const label nCells,
    const scalar beta,
    const scalar * const __restrict__ wAPtr,
    scalar * const __restrict__ pAPtr
) const
{
    const label numBlocks = (nCells + NUM_THREADS_PER_BLOCK - 1) / NUM_THREADS_PER_BLOCK;
    cudaAypxLoop<<<numBlocks, NUM_THREADS_PER_BLOCK>>>
    (
        nCells,
        beta,
        wAPtr,
        pAPtr
    );
    CHECK_LAST_CUDA_ERROR();
    return;
}


void Foam::cudaPCGExecutor::axpyLoop
(
    const label nCells,
    const scalar alpha,
    const scalar * const __restrict__ pAPtr,
    const scalar * const __restrict__ wAPtr,
    scalar * const __restrict__ psiPtr,
    scalar * const __restrict__ rAPtr
) const
{
    const label numBlocks = (nCells + NUM_THREADS_PER_BLOCK - 1) / NUM_THREADS_PER_BLOCK;
    cudaAxpyLoop<<<numBlocks, NUM_THREADS_PER_BLOCK>>>
    (
        nCells,
        alpha,
        pAPtr,
        wAPtr,
        psiPtr,
        rAPtr
    );
    CHECK_LAST_CUDA_ERROR();
    return;
}

// * * * * * * * * * * * * * Explicit instantiations  * * * * * * * * * * * //

// ************************************************************************* //

/*---------------------------------------------------------------------------*-------------------------------------------------------------------------------
    Copyright (C) 2023-2024 CINECA
    Copyright (C) 2011-2016 OpenFOAM Foundation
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

#include "cudaPBiCGExecutor.H"
#include "cudaError.H"

// * * * * * * * * * * * * * * * * CUDA Kernels  * * * * * * * * * * * * * * //

__global__
void cudaAypxLoop
(
    const int nCells,
    const double beta,
    const double * const wAPtr,
    const double * const wTPtr,
    double * const pAPtr,
    double * const pTPtr
)
{
    const int idx = blockIdx.x * blockDim.x + threadIdx.x;
    const int stride = gridDim.x * blockDim.x;
    for(int celli = idx; celli < nCells; celli += stride)

    {
        pAPtr[celli] = wAPtr[celli] + beta*pAPtr[celli];
        pTPtr[celli] = wTPtr[celli] + beta*pTPtr[celli];
    }
    return;
}

__global__
void cudaAxpyLoop
(
    const int nCells,
    const double alpha,
    const double * const pAPtr,
    const double * const wAPtr,
    const double * const wTPtr,
    double * const psiPtr,
    double * const rAPtr,
    double * const rTPtr
)
{
    const int idx = blockIdx.x * blockDim.x + threadIdx.x;
    const int stride = gridDim.x * blockDim.x;
    for(int celli = idx; celli < nCells; celli += stride)

    {
        psiPtr[celli] += alpha*pAPtr[celli];
        rAPtr[celli] -= alpha*wAPtr[celli];
        rTPtr[celli] -= alpha*wTPtr[celli];
    }
    return;
}

// * * * * * * * * * * * * Public Member Functions * * * * * * * * * * * * * //

void Foam::cudaPBiCGExecutor::aypxLoop
(
    const label nCells,
    const scalar beta,
    const scalar * const wAPtr,
    const scalar * const wTPtr,
    scalar * const pAPtr,
    scalar * const pTPtr
) const
{
    const label numBlocks = (nCells + NUM_THREADS_PER_BLOCK - 1) / NUM_THREADS_PER_BLOCK;
    cudaAypxLoop<<<numBlocks, NUM_THREADS_PER_BLOCK>>>
    (
        nCells,
        beta,
        wAPtr,
        wTPtr,
        pAPtr,
        pTPtr
    );
    CHECK_LAST_CUDA_ERROR();
    return;
}

void Foam::cudaPBiCGExecutor::axpyLoop
(
    const label nCells,
    const scalar alpha,
    const scalar * const pAPtr,
    const scalar * const wAPtr,
    const scalar * const wTPtr,
    scalar * const psiPtr,
    scalar * const rAPtr,
    scalar * const rTPtr
) const
{
    const label numBlocks = (nCells + NUM_THREADS_PER_BLOCK - 1) / NUM_THREADS_PER_BLOCK;
    cudaAxpyLoop<<<numBlocks, NUM_THREADS_PER_BLOCK>>>
    (
        nCells,
        alpha,
        pAPtr,
        wAPtr,
        wTPtr,
        psiPtr,
        rAPtr,
        rTPtr
    );
    CHECK_LAST_CUDA_ERROR();
    return;
}

// * * * * * * * * * * * * * Explicit instantiations  * * * * * * * * * * * //

// ************************************************************************* //


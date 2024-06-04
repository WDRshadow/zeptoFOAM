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

#include "cudaDiagonalPreconditionerExecutor.H"
#include "cudaError.H"

// * * * * * * * * * * * * * * * * CUDA Kernels  * * * * * * * * * * * * * * //

__global__
void cudaInitializePreconditioner
(
    const int nCells,
    const double * const DPtr,
    double * const rDPtr
)
{
    const int idx = blockIdx.x * blockDim.x + threadIdx.x;
    const int stride = gridDim.x * blockDim.x;
    for(int cell = idx; cell < nCells; cell += stride)

    {
        rDPtr[cell] = 1.0/DPtr[cell];
    }
    return;
}

__global__
void cudaApplyPreconditioner
(
    const int nCells,
    const double * const rAPtr,
    const double * const rDPtr,
    double * const wAPtr
)
{
    const int idx = blockIdx.x * blockDim.x + threadIdx.x;
    const int stride = gridDim.x * blockDim.x;
    for(int cell = idx; cell < nCells; cell += stride)

    {
        wAPtr[cell] = rDPtr[cell]*rAPtr[cell];
    }
    return;
}

// * * * * * * * * * * * * Public Member Functions * * * * * * * * * * * * * //

void Foam::cudaDiagonalPreconditionerExecutor::initializePreconditioner
(
    const deviceField<scalar>& D,
    deviceField<scalar>& rD
) const
{
    const label nCells = rD.size();

    int numBlocks = (nCells + NUM_THREADS_PER_BLOCK - 1) / NUM_THREADS_PER_BLOCK;
    cudaInitializePreconditioner<<<numBlocks, NUM_THREADS_PER_BLOCK>>>
    (
        nCells,
        D.cdata(),
        rD.data()
    );
    CHECK_LAST_CUDA_ERROR();

    return;
}

void Foam::cudaDiagonalPreconditionerExecutor::applyPreconditioner
(
    const deviceField<scalar>& rA,
    const deviceField<scalar>& rD,
    deviceField<scalar>& wA
) const
{
    const label nCells = wA.size();

    int numBlocks = (nCells + NUM_THREADS_PER_BLOCK - 1) / NUM_THREADS_PER_BLOCK;
    cudaApplyPreconditioner<<<numBlocks, NUM_THREADS_PER_BLOCK>>>
    (
        nCells,
        rA.cdata(),
        rD.cdata(),
        wA.data()
    );
    CHECK_LAST_CUDA_ERROR();

    return;
}

// * * * * * * * * * * * * * Explicit instantiations  * * * * * * * * * * * //

// ************************************************************************* //


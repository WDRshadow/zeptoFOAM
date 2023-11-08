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

#include "cudaKernels_MemoryPool.cuh"

// * * * * * * * * * * * * * * * * CUDA Kernels  * * * * * * * * * * * * * * //

__global__
void memSet_kernel(int n, int dataSize, char *target, const char *source)
{
    int ii = blockIdx.x * blockDim.x + threadIdx.x;
    int jj = ii % dataSize;
    if (ii < (n*dataSize)) target[ii] = source[jj];
    return;
}

// * * * * * * * * * * * * * *  Wrapper functions * * * * * * * * * * * * * * //

void cudaKernels::memSet(int n, int dataSize, char *target, const char *source)
{
    int numBlocks       = n*dataSize / NUM_THREADS_PER_BLOCK + 1;
    memSet_kernel<<<numBlocks, NUM_THREADS_PER_BLOCK>>>(n, dataSize, target, source);
    CHECK_LAST_CUDA_ERROR();
    return;
}

// ************************************************************************* //
#endif

// ************************************************************************* //

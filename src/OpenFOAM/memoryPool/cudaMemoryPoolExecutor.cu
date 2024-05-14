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

#include <cuda.h>
#include <cuda_runtime_api.h>

#include "label.H"
#include "scalar.H"
#include "vector.H"
#include "tensor.H"
#include "memCopyKind.H"
#include "cudaMemoryPoolExecutor.H"
#include "error.H"
#include "global.cuh"
#include "kernels.H"


// * * * * * * * * * * * * * * * * CUDA Kernels  * * * * * * * * * * * * * * //

namespace Foam
{

__global__
void cudaMemSet(uint64_t nElementsInBytes, int dataSize, char *target, const char *source)
{
    int ii = blockIdx.x * blockDim.x + threadIdx.x;
    int jj = ii % dataSize;
    if (ii < nElementsInBytes) target[ii] = source[jj];
};

__global__
void cudaMemSetOne(uint64_t nElements, scalar *target)
{
    const scalar one = 1.0;
    int ii = blockIdx.x * blockDim.x + threadIdx.x;
    if (ii < nElements) target[ii] = one;
}

}


// * * * * * * * * * * * * Public Member Functions * * * * * * * * * * * * * //

void* Foam::cudaMemoryPoolExecutor::alloc(uint64_t size) const
{
    void* ptr;
    label err = CHECK_CUDA_ERROR(cudaMalloc((void**)&ptr, size));
    if (err != 0)
    {
        FatalErrorInFunction << "ERROR: cudaMalloc returned " << err << abort(FatalError);
    }
    return ptr;
}

void Foam::cudaMemoryPoolExecutor::clear(void* ptr) const
{
    if (ptr)
    {
        label err = CHECK_CUDA_ERROR(cudaFree(ptr));
    }
}

void Foam::cudaMemoryPoolExecutor::memCopy(void* dst, const void* src, uint64_t size, memCopyKind kind) const
{
    label err = 0;
    if (kind == memCopyKind::memCopyHostToDevice)
        err = CHECK_CUDA_ERROR(cudaMemcpy(dst, src, (size_t) size, cudaMemcpyHostToDevice));
    else if (kind == memCopyKind::memCopyDeviceToHost)
        err = CHECK_CUDA_ERROR(cudaMemcpy(dst, src, (size_t) size, cudaMemcpyDeviceToHost));
    else if (kind == memCopyKind::memCopyDeviceToDevice)
        err = CHECK_CUDA_ERROR(cudaMemcpy(dst, src, (size_t) size, cudaMemcpyDeviceToDevice));
    else
        FatalErrorInFunction << "ERROR: memCopyKind not found" << abort(FatalError);

    if (err != 0)
        FatalErrorInFunction << "ERROR: cudaMemcpy returned " << err << abort(FatalError);
}

void Foam::cudaMemoryPoolExecutor::memSet(void* ptr, const size_t sizeInBytes, const void* value, size_t sizeOfValue) const
{
    label err = CHECK_CUDA_ERROR
    (
        cudaMemcpy
        (
            ptr,
            value,
            sizeOfValue,
            cudaMemcpyHostToDevice
        )
    );

    if (err != 0)
        FatalErrorInFunction << "ERROR: cudaMemcpy returned " << err << abort(FatalError);

    size_t numBlocks = (sizeInBytes - sizeOfValue + NUM_THREADS_PER_BLOCK - 1) / NUM_THREADS_PER_BLOCK;
    numBlocks= numBlocks == 0 ? 1 : numBlocks;
    Foam::cudaMemSet<<<numBlocks, NUM_THREADS_PER_BLOCK>>>
    (
        sizeInBytes - sizeOfValue,
        (int) sizeOfValue,
        (char*)ptr + sizeOfValue,
        (const char*) ptr
    );
    CHECK_LAST_CUDA_ERROR();
    deviceSynchronize();
}

void Foam::cudaMemoryPoolExecutor::memSetScalarOne(void* ptr, const size_t sizeInBytes) const
{
    Sout<< "memSet one"<< endl;
    std::cout<<std::flush;

    size_t numBlocks = (sizeInBytes + NUM_THREADS_PER_BLOCK - 1) / NUM_THREADS_PER_BLOCK;
    Foam::cudaMemSetOne<<<numBlocks, NUM_THREADS_PER_BLOCK>>>
    (
        sizeInBytes/sizeof(scalar),
        (scalar*)ptr
    );
    CHECK_LAST_CUDA_ERROR();
    deviceSynchronize();
}

void Foam::cudaMemoryPoolExecutor::memSet(void* ptr, const size_t sizeInBytes, const int value) const
{
    label err = CHECK_CUDA_ERROR
    (
        cudaMemset
        (
            ptr,
            value,
            sizeInBytes
        )
    );

    if (err != 0)
        FatalErrorInFunction << "ERROR: cudaMemcpy returned " << err << abort(FatalError);

    deviceSynchronize();
}



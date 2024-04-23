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
void cudaMemSet(int n, int dataSize, char *target, const char *source)
{
    int ii = blockIdx.x * blockDim.x + threadIdx.x;
    int jj = ii % dataSize;
    if (ii < (n*dataSize)) target[ii] = source[jj];
    return;
}

}


// * * * * * * * * * * * * Public Member Functions * * * * * * * * * * * * * //

template<typename T>
T* Foam::cudaMemoryPoolExecutor::alloc(uint64 size) const
{
    T* ptr;
    label err = CHECK_CUDA_ERROR(cudaMalloc((void **) &ptr, size));
    if (err != 0)
    {
        FatalErrorInFunction << "ERROR: cudaMalloc returned " << err << abort(FatalError);
    }
    return ptr;
}

template<typename T>
void Foam::cudaMemoryPoolExecutor::clear(T* ptr) const
{
    if (ptr)
    {
        label err = CHECK_CUDA_ERROR(cudaFree((void*) ptr));
    }
}

template<typename T, typename V>
void Foam::cudaMemoryPoolExecutor::memCopy(T* dst, const V* src, uint64 size, memCopyKind kind) const
{
    label err = 0;
    if (kind == memCopyKind::memCopyHostToDevice)
        err = CHECK_CUDA_ERROR(cudaMemcpy((void*) dst, (const void*) src, (size_t) size, cudaMemcpyHostToDevice));
    else if (kind == memCopyKind::memCopyDeviceToHost)
        err = CHECK_CUDA_ERROR(cudaMemcpy((void*) dst, (const void*) src, (size_t) size, cudaMemcpyDeviceToHost));
    else if (kind == memCopyKind::memCopyDeviceToDevice)
        err = CHECK_CUDA_ERROR(cudaMemcpy((void*) dst, (const void*) src, (size_t) size, cudaMemcpyDeviceToDevice));
    else
        FatalErrorInFunction << "ERROR: memCopyKind not found" << abort(FatalError);

    if (err != 0)
        FatalErrorInFunction << "ERROR: cudaMemcpy returned " << err << abort(FatalError);
}

template<typename T>
void Foam::cudaMemoryPoolExecutor::memSet(T* ptr, const Foam::label size, const T& value) const
{
    label err = CHECK_CUDA_ERROR
    (
        cudaMemcpy
        (
            (void*) ptr,
            (const void*) &value,
            (size_t) sizeof(T),
            cudaMemcpyHostToDevice
        )
    );

    if (err != 0)
        FatalErrorInFunction << "ERROR: cudaMemcpy returned " << err << abort(FatalError);

    label numBlocks = ((size - 1)*sizeof(T) + NUM_THREADS_PER_BLOCK - 1) / NUM_THREADS_PER_BLOCK;
    if (numBlocks)
    {
        Foam::cudaMemSet<<<numBlocks, NUM_THREADS_PER_BLOCK>>>
        (
            size - 1,
            (int) sizeof(T),
            (char*) (ptr + 1),
            (const char*) ptr
        );
        CHECK_LAST_CUDA_ERROR();
    }
    deviceSynchronize();
}

// * * * * * * * * * * * * * Explicit instantiations  * * * * * * * * * * * //

#define makecudaMemoryPoolExecutorFunctions1(T)                                                                               \
template T*     Foam::cudaMemoryPoolExecutor::alloc<T>      (uint64 size) const;                                              \
template void   Foam::cudaMemoryPoolExecutor::clear<T>      (T* ptr) const;                                                   \
template void   Foam::cudaMemoryPoolExecutor::memSet<T>     (T* ptr, const Foam::label size, const T& value) const;

#define makecudaMemoryPoolExecutorFunctions2(T, V)                                                                             \
template void   Foam::cudaMemoryPoolExecutor::memCopy<T, V> (T* dst, const V* src, uint64 size, Foam::memCopyKind kind) const;


makecudaMemoryPoolExecutorFunctions1(char)
makecudaMemoryPoolExecutorFunctions1(Foam::label)
makecudaMemoryPoolExecutorFunctions1(Foam::scalar)
makecudaMemoryPoolExecutorFunctions1(Foam::vector)
makecudaMemoryPoolExecutorFunctions1(Foam::tensor)

makecudaMemoryPoolExecutorFunctions2(char, Foam::label)
makecudaMemoryPoolExecutorFunctions2(char, Foam::scalar)
makecudaMemoryPoolExecutorFunctions2(char, Foam::vector)
makecudaMemoryPoolExecutorFunctions2(char, Foam::tensor)
makecudaMemoryPoolExecutorFunctions2(char, char)
makecudaMemoryPoolExecutorFunctions2(Foam::label, Foam::label)
makecudaMemoryPoolExecutorFunctions2(Foam::scalar, Foam::scalar)
makecudaMemoryPoolExecutorFunctions2(Foam::vector, Foam::vector)
makecudaMemoryPoolExecutorFunctions2(Foam::tensor, Foam::tensor)


// ************************************************************************* //


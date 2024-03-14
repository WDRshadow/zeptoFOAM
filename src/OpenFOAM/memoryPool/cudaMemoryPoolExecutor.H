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

Class
    cudaMemoryPoolExecutor

Description
    cuda Visitor of the fixedSizeMemoryPool class

SourceFiles
    cudaMemoryPoolExecutor.H
    cudaMemoryPoolExecutor.C
*/


#ifndef cuda_Memory_Pool_Executor_H
#define cuda_Memory_Pool_Executor_H

#include <iostream>

#include <cuda.h>
#include <cuda_runtime_api.h>

#include "error.H"
#include "memCopyKind.H"
#include "global.cuh"
#include "kernels.H"


namespace Foam
{

// * * * * * * * * * * * * * * * * CUDA Kernels  * * * * * * * * * * * * * * //

__global__
void cudaMemSet(int n, int dataSize, char *target, const char *source)
{
    int ii = blockIdx.x * blockDim.x + threadIdx.x;
    int jj = ii % dataSize;
    if (ii < (n*dataSize)) target[ii] = source[jj];
    return;
}


class cudaMemoryPoolExecutor
{
public:

    cudaMemoryPoolExecutor() {};

    ~cudaMemoryPoolExecutor() {};

    label memAlignBytes() const 
    {
        return 16; // Check value
    }

    template<typename T>
    T* alloc(uint64 size) const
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
    void clear(T* ptr) const
    {
        if (ptr)
        {
            label err = CHECK_CUDA_ERROR(cudaFree((void*) ptr));
        }
    }

    template<typename T, typename V>
    void memCopy(T* dst, const V* src, uint64 size, memCopyKind kind) const
    {
	label err;
        if (kind == memCopyKind::memCopyHostToDevice):
            err = CHECK_CUDA_ERROR(cudaMemcpy((void*) dst, (const void*) src, (size_t) size, cudaMemcpyHostToDevice));
        else if (kind == memCopyKind::memCopyDeviceToHost):
            err = CHECK_CUDA_ERROR(cudaMemcpy((void*) dst, (const void*) src, (size_t) size, cudaMemcpyDeviceToHost));
        else if (kind == memCopyKind::memCopyDeviceToDevice):
	    err = CHECK_CUDA_ERROR(cudaMemcpy((void*) dst, (const void*) src, (size_t) size, cudaMemcpyDeviceToDevice));
        else:
	    FatalErrorInFunction << "ERROR: memCopyKind not found" << abort(FatalError);

	if (err != 0)
            FatalErrorInFunction << "ERROR: cudaMemcpy returned " << err << abort(FatalError);
    }

    template<typename T>
    void memSet(T* ptr, const label size, const T& value) const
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
        
	int numBlocks = ((size - 1)*sizeof(T) + NUM_THREADS_PER_BLOCK - 1) / NUM_THREADS_PER_BLOCK;
        cudaMemSet<<<numBlocks, NUM_THREADS_PER_BLOCK>>>
        (
            size - 1,
            (int) sizeof(T),
            (char*) (ptr + 1),
            (const char*) ptr
        );
        CHECK_LAST_CUDA_ERROR();
        deviceSynchronize();
    }
};

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

} // End namespace Foam

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

#endif

// ************************************************************************* //


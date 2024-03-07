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


// ************************************************************************* //

#include <cuda.h>
#include <cuda_runtime_api.h>

#include "cudaMemoryPool.H"
#include "global.cuh"
#include "kernels.H"

/* Null, because instance will be initialized on demand. */
Foam::cudaMemoryPool* Foam::cudaMemoryPool::instance = 0;

Foam::cudaMemoryPool* Foam::cudaMemoryPool::getInstance(uint64 estimatedNumBytes)
{
    if (instance == 0)
    {
        instance = new cudaMemoryPool(estimatedNumBytes);
    }

    return instance;
}

Foam::cudaMemoryPool* Foam::cudaMemoryPool::getInstance() { return instance; }

// * * * * * * * * * * * * * * * * CUDA Kernels  * * * * * * * * * * * * * * //

__global__
void cudaMemSet(int n, int dataSize, char *target, const char *source)
{
    int ii = blockIdx.x * blockDim.x + threadIdx.x;
    int jj = ii % dataSize;
    if (ii < (n*dataSize)) target[ii] = source[jj];
    return;
}

// * * * * * * * * * * * * * * * Constructors  * * * * * * * * * * * * * * * //


// Constructor
Foam::cudaMemoryPool::cudaMemoryPool(uint64 estimatedNumBytes):
    Foam::MemoryPool::MemoryPool(estimatedNumBytes)
{
    if (estimatedNumBytes > 0)
    {
        // Allocates memory pool
        int err = CHECK_CUDA_ERROR(cudaMalloc((void **) &this->v_, estimatedNumBytes));
        if (err != 0)
        {
            FatalErrorInFunction << "ERROR: cudaMalloc returned " << err << abort(FatalError);
        }
        this->size_ = estimatedNumBytes;
    }
    this->unusedBlockList_.insert(blockPair(this->v_, this->size_));
    this->unallocatedSize_ = this->size_;
};

// * * * * * * * * * * * * * Public Member Functions  * * * * * * * * * * * //

// Class destructor
Foam::cudaMemoryPool::~cudaMemoryPool()
{
    if (this->v_)
    {
        int err = CHECK_CUDA_ERROR(cudaFree((void*) this->v_));
    }
};

// Push function
template<typename T>
T* Foam::cudaMemoryPool::allocate(uint64 size, const T* ptr)
{
    uint64 sizeAvailable;
    size *= sizeof(T);
    uint64 sizeAlingned = CUDA_MEM_ALIGN_BYTES*((size + CUDA_MEM_ALIGN_BYTES - 1)/CUDA_MEM_ALIGN_BYTES);
    if (!size)
    {
        memPoolDebug("\t\t");
        Info << "WARNING: trying to allocate a block of zero size." << nl;
        return nullptr;
    }
    for ( blockList::iterator ii = this->unusedBlockList_.begin(); ii != this->unusedBlockList_.end(); ii++ )
    {
        sizeAvailable = ii->second;
        if (sizeAlingned <= sizeAvailable)
        {
            char* head = ii->first;
            this->usedBlockList_.insert(blockPair(head, size));
            memPoolDebug("\t\tAllocated block of size %llu at address %llu\n", size, sizeAlingned);
            this->unusedBlockList_.erase(head);
            if (sizeAvailable - sizeAlingned > 0)
                this->unusedBlockList_.insert(blockPair(head + sizeAlingned, sizeAvailable - sizeAlingned));
            if (ptr != nullptr)
            {
                int err = CHECK_CUDA_ERROR(cudaMemcpy((void*) head, (const void*) ptr, (size_t) size, cudaMemcpyHostToDevice));
                if (err != 0)
                    FatalErrorInFunction << "ERROR: cudaMemcpy returned " << err << abort(FatalError);
            }
            this->allocatedSize_   += sizeAlingned;
            this->unallocatedSize_ -= sizeAlingned;

            uint64 totOccupancy = head + sizeAlingned - this->v_;
            if (totOccupancy > this->maxOccupancy_)
            {
                this->maxOccupancy_ = totOccupancy;
            }

            return (T*) head;
        }
    }
    Info << "ERROR: no large enough block in memory in pool!" << nl;
    return nullptr;
};

// free function
template<typename T>
void Foam::cudaMemoryPool::free(T* ptr)
{
    blockList::iterator block = this->usedBlockList_.find((char*) ptr);
    if (block == this->usedBlockList_.end())
    {
        memPoolDebug("\t\t");
        printf("WARNING: trying to deallocate non-existent block at address %llu\n", reinterpret_cast<uint64>(ptr));
        return;
    }
    uint64 sizeAlingned = CUDA_MEM_ALIGN_BYTES*((block->second + CUDA_MEM_ALIGN_BYTES - 1)/CUDA_MEM_ALIGN_BYTES);
    this->unusedBlockList_.insert(blockPair(block->first, sizeAlingned));
    this->allocatedSize_   -= sizeAlingned;
    this->unallocatedSize_ += sizeAlingned;
    this->usedBlockList_.erase((char*) ptr);
    memPoolDebug("\t\tDeallocated block of size %llu at address %llu\n", sizeAlingned, ptr);
    block = this->unusedBlockList_.find((char*) ptr);
    // Check if previous empty block is contiguous
    if (block != this->unusedBlockList_.begin())
    {
        blockList::iterator block_previous = block;
        block_previous--;
        if (block_previous->first + block_previous->second == block->first)
        {
            block_previous->second += block->second;
            this->unusedBlockList_.erase(block->first);
            block = block_previous;
        }
    }
    // Check if following empty block is contiguous
    if (block != this->unusedBlockList_.end())
    {
        blockList::iterator block_following = block;
        block_following++;
        if (block_following != this->unusedBlockList_.end())
        {
            if (block->first + block->second == block_following->first)
            {
                block->second += block_following->second;
                this->unusedBlockList_.erase(block_following->first);
            }
        }
    }

    return;
};

// Returns size of array (in bytes if type not specified)
template<typename T>
uint64 Foam::cudaMemoryPool::arraySize(T* poolPtr)
{
    blockList::iterator mapElement = this->usedBlockList_.find((char*) poolPtr);
    if (mapElement == this->usedBlockList_.end())
    {
        printf("ERROR: no allocated block found at address %llu!\n", reinterpret_cast<uint64>(poolPtr));
        return 0;
    }
    return mapElement->second / sizeof(T);
};

// Copies data in pool
template<typename T>
void Foam::cudaMemoryPool::copyIn(T* poolPtr, const T* const ptr, uint64 nElements, uint64 offset)
{
    if (poolPtr != nullptr)
    {
        poolPtr += offset;
        nElements *= sizeof(T);
        blockList::iterator mapElement = this->usedBlockList_.find((char*) poolPtr);
        uint64 sizeInBytes = mapElement->second - offset * sizeof(T);
        if (nElements != 0 && nElements <= sizeInBytes) sizeInBytes = nElements;
        int err = CHECK_CUDA_ERROR(cudaMemcpy((void*) poolPtr, (const void*) ptr, (size_t) sizeInBytes, cudaMemcpyHostToDevice));
        if (err != 0)
            FatalErrorInFunction << "ERROR: cudaMemcpy returned " << err << abort(FatalError);
    }
    return;
};

// Copies data from pool
template<typename T>
void Foam::cudaMemoryPool::copyOut(T* poolPtr, const T* ptr, uint64 nElements, uint64 offset)
{
    if (poolPtr != nullptr)
    {
        poolPtr += offset;
        nElements *= sizeof(T);
        blockList::iterator mapElement = this->usedBlockList_.find((char*) poolPtr);
        uint64 sizeInBytes = mapElement->second - offset * sizeof(T);
        if (nElements != 0 && nElements <= sizeInBytes) sizeInBytes = nElements;
        int err = CHECK_CUDA_ERROR(cudaMemcpy((void*) ptr, (const void*) poolPtr, (size_t) sizeInBytes, cudaMemcpyDeviceToHost));
        if (err != 0)
            FatalErrorInFunction << "ERROR: cudaMemcpy returned " << err << abort(FatalError);
    }
    return;
};

// Set the memory to a value for each byte of specified memory
template<typename T>
void Foam::cudaMemoryPool::memSet(T* poolPtr, const T& value, uint64 nElements, uint64 offset)
{
    if (poolPtr != nullptr)
    {
        poolPtr += offset;
        blockList::iterator mapElement = this->usedBlockList_.find((char*) poolPtr);
        int size = mapElement->second / sizeof(T) - offset;
        if (nElements != 0 && nElements <= static_cast<uint64>(size)) size = nElements;
        int err = CHECK_CUDA_ERROR
        (
            cudaMemcpy
            (
                (void*) poolPtr,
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
            (char*) (poolPtr + 1),
            (const char*) poolPtr
        );
        CHECK_LAST_CUDA_ERROR();
        deviceSynchronize();
    }
    return;
}

// Copy from one block of the memory pool to another
template<typename T>
void Foam::cudaMemoryPool::memCopy(T* tgtPtr, const T* srcPtr, uint64 nElements, uint64 tgtOffset, uint64 srcOffset)
{
    blockList::iterator tgtElement = this->usedBlockList_.find((char*) tgtPtr);
    if (tgtElement == this->usedBlockList_.end())
    {
        printf("ERROR: no allocated block found at target address %llu!\n", reinterpret_cast<uint64>(tgtPtr));
        return;
    }
    blockList::iterator srcElement = this->usedBlockList_.find((char*) srcPtr);
    if (srcElement == this->usedBlockList_.end())
    {
        printf("ERROR: no allocated block found at source address %llu!\n", reinterpret_cast<uint64>(srcPtr));
        return;
    }
    T* srcPtrOffset = const_cast<T*>(srcPtr) + srcOffset;
    tgtPtr += tgtOffset;
    nElements *= sizeof(T);
    uint64 srcSizeInBytes = srcElement->second - srcOffset * sizeof(T);
    if (nElements != 0 && nElements <= srcSizeInBytes) srcSizeInBytes = nElements;
    uint64 tgtSizeInBytes = tgtElement->second;
    if (tgtSizeInBytes < srcSizeInBytes)
    {
        printf("ERROR: not enough space in target block!\n");
        return;
    }
    int err = CHECK_CUDA_ERROR(cudaMemcpy((void*) tgtPtr, (const void*) srcPtrOffset, (size_t) srcSizeInBytes, cudaMemcpyDeviceToDevice));
    if (err != 0)
        FatalErrorInFunction << "ERROR: cudaMemcpy returned " << err << abort(FatalError);
    return;
}

// * * * * * * * * * * * * * Explicit instantiations  * * * * * * * * * * * //

#define makecudaMemoryPoolFunctions(T)                                                                                 \
template uint64 Foam::cudaMemoryPool::arraySize<T>  (T* poolPtr);                                                      \
template void   Foam::cudaMemoryPool::copyIn<T>     (T* poolPtr, const T* const ptr, uint64 nElements, uint64 offset); \
template void   Foam::cudaMemoryPool::copyOut<T>    (T* poolPtr, const T* ptr, uint64 nElements, uint64 offset);       \
template void   Foam::cudaMemoryPool::memSet<T>     (T* poolPtr, const T& value, uint64 nElements, uint64 offset);     \
template void   Foam::cudaMemoryPool::memCopy<T>    (T* tgtPtr, const T* srcPtr, uint64 nElements, uint64 tgtOffset, uint64 srcOffset);           \
template T*     Foam::cudaMemoryPool::allocate<T>   (uint64 size, const T* ptr);                                       \
template void   Foam::cudaMemoryPool::free<T>       (T* ptr);

makecudaMemoryPoolFunctions(char)
makecudaMemoryPoolFunctions(Foam::label)
makecudaMemoryPoolFunctions(Foam::scalar)
makecudaMemoryPoolFunctions(Foam::vector)
makecudaMemoryPoolFunctions(Foam::tensor)

// ************************************************************************* //

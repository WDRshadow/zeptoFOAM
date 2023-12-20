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

#include "cudaMemoryPool.H"
#include <cuda.h>
#include <cuda_runtime_api.h>
#include "cudaMemoryPool.cuh"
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

// * * * * * * * * * * * * * * * Constructors  * * * * * * * * * * * * * * * //


// Constructor
Foam::cudaMemoryPool::cudaMemoryPool(uint64 estimatedNumBytes):
    Foam::MemoryPool::MemoryPool(estimatedNumBytes)
{
    if (estimatedNumBytes > 0)
    {
        // Allocates memory pool
        int err = CHECK_CUDA_ERROR(cudaMalloc(reinterpret_cast<void **>(&this->v_), estimatedNumBytes));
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
        int err = CHECK_CUDA_ERROR(cudaFree(static_cast<void*>(this->v_)));
    }
};

// Push function
template<typename T>
T* Foam::cudaMemoryPool::allocate(uint64 size, T* ptr)
{
    uint64 sizeAvailable;
    size *= sizeof(T);
    if (!size)
    {
        memPoolDebug("\t\t");
        Info << "WARNING: trying to allocate a block of zero size." << nl;
        return nullptr;
    }
    for ( blockList::iterator ii = this->unusedBlockList_.begin(); ii != this->unusedBlockList_.end(); ii++ )
    {
        sizeAvailable = ii->second;
        if (size <= sizeAvailable)
        {
            char* head = ii->first;
            this->usedBlockList_.insert(blockPair(head, size));
            memPoolDebug("\t\tAllocated block of size %llu at address %llu\n", reinterpret_cast<uint64>(size), reinterpret_cast<uint64>(head));
            this->unusedBlockList_.erase(head);
            if (sizeAvailable - size > 0)
                this->unusedBlockList_.insert(blockPair(head + size, sizeAvailable - size));
            if (ptr != nullptr)
            {
                int err = CHECK_CUDA_ERROR(cudaMemcpy(static_cast<void*>(head), static_cast<const void*>(ptr),  static_cast<size_t>(size), cudaMemcpyHostToDevice));
                if (err != 0)
                    FatalErrorInFunction << "ERROR: cudaMemcpy returned " << err << abort(FatalError);
            }
            this->allocatedSize_   += size;
            this->unallocatedSize_ -= size;

            uint64 totOccupancy = head + size - this->v_;
            if (totOccupancy > this->maxOccupancy_)
            {
                this->maxOccupancy_ = totOccupancy;
            } 

            return reinterpret_cast<T*>(head);
        }
    }
    Info << "ERROR: no large enough block in memory in pool!" << nl;
    return nullptr;
};

// free function
template<typename T>
void Foam::cudaMemoryPool::free(T* ptr)
{
    blockList::iterator block = this->usedBlockList_.find(reinterpret_cast<char*>(ptr));
    if (block == this->usedBlockList_.end())
    {
        memPoolDebug("\t\t");
        printf("WARNING: trying to deallocate non-existent block at address %llu\n", reinterpret_cast<uint64>(ptr));
        return;
    }
    this->unusedBlockList_.insert(blockPair(block->first, block->second));
    this->allocatedSize_   -= block->second;
    this->unallocatedSize_ += block->second;
    this->usedBlockList_.erase(reinterpret_cast<char*>(ptr));
    memPoolDebug("\t\tDeallocated block of size %llu at address %llu\n", reinterpret_cast<uint64>(block->second), reinterpret_cast<uint64>(ptr));
    block = this->unusedBlockList_.find(reinterpret_cast<char*>(ptr));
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
    blockList::iterator mapElement = this->usedBlockList_.find(reinterpret_cast<char*>(poolPtr));
    if (mapElement == this->usedBlockList_.end())
    {
        printf("ERROR: no allocated block found at address %llu!\n", reinterpret_cast<uint64>(poolPtr));
        return 0;
    }
    return mapElement->second / sizeof(T);
};

// Copies data in pool
template<typename T>
void Foam::cudaMemoryPool::copyIn(T* poolPtr, T* ptr, uint64 nElements, uint64 offset)
{
    if (poolPtr != nullptr)
    {
        poolPtr += offset;
        nElements *= sizeof(T);
        blockList::iterator mapElement = this->usedBlockList_.find(reinterpret_cast<char*>(poolPtr));
        uint64 sizeInBytes = mapElement->second - offset * sizeof(T);
        if (nElements != 0 && nElements <= sizeInBytes) sizeInBytes = nElements;
        int err = CHECK_CUDA_ERROR(cudaMemcpy(static_cast<void*>(poolPtr), static_cast<const void*>(ptr), static_cast<size_t>(sizeInBytes), cudaMemcpyHostToDevice));
        if (err != 0)
            FatalErrorInFunction << "ERROR: cudaMemcpy returned " << err << abort(FatalError);
    }
    return;
};

// Copies data from pool
template<typename T>
void Foam::cudaMemoryPool::copyOut(T* poolPtr, T* ptr, uint64 nElements, uint64 offset)
{
    if (poolPtr != nullptr)
    {
        poolPtr += offset;
        nElements *= sizeof(T);
        blockList::iterator mapElement = this->usedBlockList_.find(reinterpret_cast<char*>(poolPtr));
        uint64 sizeInBytes = mapElement->second - offset * sizeof(T);
        if (nElements != 0 && nElements <= sizeInBytes) sizeInBytes = nElements;
        int err = CHECK_CUDA_ERROR(cudaMemcpy(static_cast<void*>(poolPtr), static_cast<const void*>(poolPtr), static_cast<size_t>(sizeInBytes), cudaMemcpyDeviceToHost));
        if (err != 0)
            FatalErrorInFunction << "ERROR: cudaMemcpy returned " << err << abort(FatalError);
    }
    return;
};

// Set the memory to a value for each byte of specified memory
template<typename T>
void Foam::cudaMemoryPool::memSet(T* poolPtr, T& value, uint64 nElements, uint64 offset)
{
    if (poolPtr != nullptr)
    {
        poolPtr += offset;
        blockList::iterator mapElement = this->usedBlockList_.find(reinterpret_cast<char*>(poolPtr));
        int size = mapElement->second / sizeof(T) - offset;
        if (nElements != 0 && nElements <= static_cast<uint64>(size)) size = nElements;
        int err = CHECK_CUDA_ERROR(cudaMemcpy(static_cast<void*>(poolPtr), static_cast<const void*>(&value), static_cast<size_t>(sizeof(T)), cudaMemcpyHostToDevice));
        if (err != 0)
            FatalErrorInFunction << "ERROR: cudaMemcpy returned " << err << abort(FatalError);
        cudaKernels::memSet(size - 1, static_cast<int>(sizeof(T)), reinterpret_cast<char*>(poolPtr + 1), reinterpret_cast<const char*>(poolPtr));
        deviceSynchronize();
    }
    return;
}

// Copy from one block of the memory pool to another
template<typename T>
void Foam::cudaMemoryPool::memCopy(T* tgtPtr, T* srcPtr, uint64 nElements, uint64 offset)
{
    blockList::iterator tgtElement = this->usedBlockList_.find(reinterpret_cast<char*>(tgtPtr));
    if (tgtElement == this->usedBlockList_.end())
    {
        printf("ERROR: no allocated block found at target address %llu!\n", reinterpret_cast<uint64>(tgtPtr));
        return;
    }
    blockList::iterator srcElement = this->usedBlockList_.find(reinterpret_cast<char*>(srcPtr));
    if (srcElement == this->usedBlockList_.end())
    {
        printf("ERROR: no allocated block found at source address %llu!\n", reinterpret_cast<uint64>(srcPtr));
        return;
    }
    srcPtr += offset;
    nElements *= sizeof(T);
    uint64 srcSizeInBytes = srcElement->second - offset * sizeof(T);
    if (nElements != 0 && nElements <= srcSizeInBytes) srcSizeInBytes = nElements;
    uint64 tgtSizeInBytes = tgtElement->second;
    if (tgtSizeInBytes < srcSizeInBytes)
    {
        printf("ERROR: not enough space in target block!\n");
        return;
    }
    int err = CHECK_CUDA_ERROR(cudaMemcpy(static_cast<void*>(tgtPtr), static_cast<const void*>(srcPtr), static_cast<size_t>(srcSizeInBytes), cudaMemcpyDeviceToDevice));
    if (err != 0)
        FatalErrorInFunction << "ERROR: cudaMemcpy returned " << err << abort(FatalError);
    return;
}

// * * * * * * * * * * * * * Explicit instantiations  * * * * * * * * * * * //

#define makecudaMemoryPoolFunctions(T)                                                                                \
template uint64 Foam::cudaMemoryPool::arraySize<T>  (T* poolPtr);                                                     \
template void   Foam::cudaMemoryPool::copyIn<T>     (T* poolPtr, T* ptr, uint64 nElements, uint64 offset);            \
template void   Foam::cudaMemoryPool::copyOut<T>    (T* poolPtr, T* ptr, uint64 nElements, uint64 offset);            \
template void   Foam::cudaMemoryPool::memSet<T>     (T* poolPtr, T& value, uint64 nElements, uint64 offset);          \
template void   Foam::cudaMemoryPool::memCopy<T>    (T* tgtPtr, T* srcPtr, uint64 nElements, uint64 offset);          \
template T*     Foam::cudaMemoryPool::allocate<T>   (uint64 size, T* ptr);                                            \
template void   Foam::cudaMemoryPool::free<T>       (T* ptr);

makecudaMemoryPoolFunctions(char)
makecudaMemoryPoolFunctions(Foam::label)
makecudaMemoryPoolFunctions(Foam::scalar)
makecudaMemoryPoolFunctions(Foam::vector)

// ************************************************************************* //
#endif

// ************************************************************************* //

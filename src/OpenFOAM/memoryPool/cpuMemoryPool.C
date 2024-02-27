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

#include "cpuMemoryPool.H"
#include <cstring>


/* Null, because instance will be initialized on demand. */
Foam::cpuMemoryPool* Foam::cpuMemoryPool::instance = 0;

Foam::cpuMemoryPool* Foam::cpuMemoryPool::getInstance(uint64 estimatedNumBytes)
{
    if (instance == 0)
    {
        instance = new cpuMemoryPool(estimatedNumBytes);
    }

    return instance;
}

Foam::cpuMemoryPool* Foam::cpuMemoryPool::getInstance() { return instance; }


// * * * * * * * * * * * * * * * Constructors  * * * * * * * * * * * * * * * //


// Constructor
Foam::cpuMemoryPool::cpuMemoryPool(uint64 estimatedNumBytes):
    Foam::MemoryPool::MemoryPool(estimatedNumBytes)
{
    if (estimatedNumBytes > 0)
    {
        // Allocates memory pool
        this->v_ = new char[estimatedNumBytes];
        this->size_ = estimatedNumBytes;
    }
    this->unusedBlockList_.insert(blockPair(this->v_, this->size_));
    this->unallocatedSize_ = this->size_;
};

// * * * * * * * * * * * * * Public Member Functions  * * * * * * * * * * * //

// Class destructor
Foam::cpuMemoryPool::~cpuMemoryPool()
{
    if (this->v_)
    {
        delete [] this->v_;
    }
};

// Push function
template<typename T>
T* Foam::cpuMemoryPool::allocate(uint64 size, const T* ptr)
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
        if (!size)
        {
            // printf("\t\tWARNING: allocating zero-size block!!\n");
            return nullptr;
        }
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
                memcpy(static_cast<void*>(head), static_cast<const void*>(ptr), static_cast<size_t>(size));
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
void Foam::cpuMemoryPool::free(T* ptr)
{
    blockList::iterator block = this->usedBlockList_.find(reinterpret_cast<char*>(ptr));
    if (block == this->usedBlockList_.end())
    {
        memPoolDebug("\t\t");
            printf("\t\tWARNING: trying to deallocate non-existent block at address %llu\n", reinterpret_cast<uint64>(ptr));
        return;
    }
    this->unusedBlockList_.insert(blockPair(block->first, block->second));
    memPoolDebug("\t\tDeallocated block of size %llu at address %llu\n", reinterpret_cast<uint64>(block->second), reinterpret_cast<uint64>(ptr));
    this->allocatedSize_   -= block->second;
    this->unallocatedSize_ += block->second;
    this->usedBlockList_.erase(reinterpret_cast<char*>(ptr));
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
uint64 Foam::cpuMemoryPool::arraySize(T* poolPtr)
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
void Foam::cpuMemoryPool::copyIn(T* poolPtr, const T* const ptr, uint64 nElements, uint64 offset)
{
    if (poolPtr != nullptr)
    {
        poolPtr += offset;
        nElements *= sizeof(T);
        blockList::iterator mapElement = this->usedBlockList_.find(reinterpret_cast<char*>(poolPtr));
        uint64 sizeInBytes = mapElement->second - offset * sizeof(T);
        if (nElements != 0 && nElements <= sizeInBytes) sizeInBytes = nElements;
        memcpy(static_cast<void*>(poolPtr), static_cast<const void*>(ptr), static_cast<size_t>(sizeInBytes));
    }
    return;
};

// Copies data from pool
template<typename T>
void Foam::cpuMemoryPool::copyOut(T* poolPtr, const T* ptr, uint64 nElements, uint64 offset)
{
    if (poolPtr != nullptr)
    {
        poolPtr += offset;
        nElements *= sizeof(T);
        blockList::iterator mapElement = this->usedBlockList_.find(reinterpret_cast<char*>(poolPtr));
        uint64 sizeInBytes = mapElement->second - offset * sizeof(T);
        if (nElements != 0 && nElements <= sizeInBytes) sizeInBytes = nElements;
        memcpy(static_cast<void*>(const_cast<T*>(ptr)), static_cast<const void*>(poolPtr), static_cast<size_t>(sizeInBytes));
    }
    return;
};

// Set the memory to a value for each byte of specified memory
template<typename T>
void Foam::cpuMemoryPool::memSet(T* poolPtr, const T& value, uint64 nElements, uint64 offset)
{
    if (poolPtr != nullptr)
    {
        poolPtr += offset;
        blockList::iterator mapElement = this->usedBlockList_.find(reinterpret_cast<char*>(poolPtr));
        int size = mapElement->second / sizeof(T) - offset;
        if (nElements != 0 && nElements <= static_cast<uint64>(size)) size = nElements;
        std::fill_n(poolPtr, size, value);
    }
    return;
}

// Copy from one block of the memory pool to another
template<typename T>
void Foam::cpuMemoryPool::memCopy(T* tgtPtr, T* srcPtr, uint64 nElements, uint64 offset)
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
    memcpy(static_cast<void*>(tgtPtr), static_cast<const void*>(srcPtr), static_cast<size_t>(srcSizeInBytes));
    return;
}

// * * * * * * * * * * * * * Explicit instantiations  * * * * * * * * * * * //

#define makecpuMemoryPoolFunctions(T)                                                                                 \
template uint64 Foam::cpuMemoryPool::arraySize<T>  (T* poolPtr);                                                      \
template void   Foam::cpuMemoryPool::copyIn<T>     (T* poolPtr, const T* const ptr, uint64 nElements, uint64 offset); \
template void   Foam::cpuMemoryPool::copyOut<T>    (T* poolPtr, const T* ptr, uint64 nElements, uint64 offset);       \
template void   Foam::cpuMemoryPool::memSet<T>     (T* poolPtr, const T& value, uint64 nElements, uint64 offset);     \
template void   Foam::cpuMemoryPool::memCopy<T>    (T* tgtPtr, T* srcPtr, uint64 nElements, uint64 offset);           \
template T*     Foam::cpuMemoryPool::allocate<T>   (uint64 size, const T* ptr);                                       \
template void   Foam::cpuMemoryPool::free<T>       (T* ptr);

makecpuMemoryPoolFunctions(char)
makecpuMemoryPoolFunctions(Foam::label)
makecpuMemoryPoolFunctions(Foam::scalar)
makecpuMemoryPoolFunctions(Foam::vector)
makecpuMemoryPoolFunctions(Foam::tensor)


// ************************************************************************* //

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

#include <cstring>
#include "memCopyKind.H"
#include "fixedSizeMemoryPool.H"


/* Null, because instance will be initialized on demand. */
Foam::fixedSizeMemoryPool* Foam::fixedSizeMemoryPool::instance = 0;

Foam::fixedSizeMemoryPool* Foam::fixedSizeMemoryPool::getInstance(uint64 estimatedNumBytes)
{
    if (instance == 0)
    {
#ifdef have_cuda
        cudaMemoryPoolExecutor exec {};
#else
        cpuMemoryPoolExecutor exec {};
#endif
        instance = new fixedSizeMemoryPool(exec, estimatedNumBytes);
    }
    return instance;
}

Foam::fixedSizeMemoryPool* Foam::fixedSizeMemoryPool::getInstance()
{
    return instance;
}

// * * * * * * * * * * * * * * * Constructors  * * * * * * * * * * * * * * * //

Foam::fixedSizeMemoryPool::fixedSizeMemoryPool(const memoryPoolExecutor& exec, uint64 estimatedNumBytes):
    Foam::MemoryPool::MemoryPool(estimatedNumBytes),
    exec_(exec)
{
    if (estimatedNumBytes > 0)
    {
        void* ptr = nullptr;
        std::visit([this, &ptr, estimatedNumBytes](const auto& exec)
                   { ptr = exec.template alloc<char>(estimatedNumBytes); },
                   exec_);
    this->v_ = static_cast<char*>(ptr);
    this->size_ = estimatedNumBytes;
    }

    this->unusedBlockList_.insert(blockPair(this->v_, this->size_));
    this->unallocatedSize_ = this->size_;
};

// * * * * * * * * * * * * * * * Destructors  * * * * * * * * * * * * * * * //

Foam::fixedSizeMemoryPool::~fixedSizeMemoryPool()
{
    if (this->v_)
    {
        std::visit([this](const auto& exec)
                   { exec.template clear<char>(this->v_); },
                   exec_);
    }
};

// * * * * * * * * * * * * * Public Member Functions  * * * * * * * * * * * //

template<typename T>
T* Foam::fixedSizeMemoryPool::allocate(uint64 size, const T* ptr)
{
    uint64 sizeAvailable;
    size *= sizeof(T);

    label memAlignBytes;
    std::visit([this, &memAlignBytes](const auto& exec)
                   { memAlignBytes = exec.memAlignBytes(); },
                   exec_);

    uint64 sizeAligned = memAlignBytes*((size + memAlignBytes - 1)/memAlignBytes);

    if (!size)
    {
        Info << "WARNING: trying to allocate a block of zero size." << nl;
        return nullptr;
    }

    for (blockList::iterator ii=this->unusedBlockList_.begin(); ii!=this->unusedBlockList_.end(); ++ii)
    {
        sizeAvailable = ii->second;
        if (sizeAligned <= sizeAvailable)
        {
            char* head = ii->first;
            this->usedBlockList_.insert(blockPair(head, size));

            memPoolDebug("\t\tAllocated block of size %llu at address %llu\n",
            reinterpret_cast<uint64>(size), reinterpret_cast<uint64>(head));
            this->unusedBlockList_.erase(head);

            if (sizeAvailable - sizeAligned > 0)
                this->unusedBlockList_.insert(blockPair(head + sizeAligned, sizeAvailable - sizeAligned));

            if (ptr != nullptr)
            {
                std::visit([this, head, ptr, size](const auto& exec)
                    { exec.template memCopy<char, T>(head, ptr, size, memCopyKind::memCopyHostToDevice); },
                    exec_);
            }

            this->allocatedSize_   += sizeAligned;
            this->unallocatedSize_ -= sizeAligned;

            uint64 totOccupancy = head + sizeAligned - this->v_;

            if (totOccupancy > this->maxOccupancy_)
            {
                this->maxOccupancy_ = totOccupancy;
            }

            return reinterpret_cast<T*>(head);
        }
    }

    Info << "ERROR: no large enough block in memory in pool!" << nl;
    memPoolDebug("\t\tFailed to allocate block of size %llu\n",
                    reinterpret_cast<uint64>(size));
    return nullptr;
};

// free function
template<typename T>
void Foam::fixedSizeMemoryPool::free(T* ptr)
{
    blockList::iterator block = this->usedBlockList_.find(reinterpret_cast<char*>(ptr));

    if (block == this->usedBlockList_.end())
    {
        memPoolDebug("\t\t");
            printf("\t\tWARNING: trying to deallocate non-existent block at address %llu\n", reinterpret_cast<uint64>(ptr));
        return;
    }

    label memAlignBytes;
    std::visit([this, &memAlignBytes](const auto& exec)
                   { memAlignBytes = exec.memAlignBytes(); },
                   exec_);

    uint64 sizeAligned = memAlignBytes*((block->second + memAlignBytes - 1)/memAlignBytes);

    this->unusedBlockList_.insert(blockPair(block->first, sizeAligned));
    memPoolDebug("\t\tDeallocated block of size %llu at address %llu\n",
                 reinterpret_cast<uint64>(sizeAligned), reinterpret_cast<uint64>(ptr));

    this->allocatedSize_   -= sizeAligned;
    this->unallocatedSize_ += sizeAligned;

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
};

// Returns size of array (in bytes if type not specified)
template<typename T>
uint64 Foam::fixedSizeMemoryPool::arraySize(T* poolPtr)
{
    blockList::iterator mapElement = this->usedBlockList_.find(reinterpret_cast<char*>(poolPtr));
    if (mapElement == this->usedBlockList_.end())
    {
        printf("ERROR: no allocated block found at address %llu!\n", reinterpret_cast<uint64>(poolPtr));
        return 0;
    }
    return mapElement->second / sizeof(T);
};

template<typename T>
void Foam::fixedSizeMemoryPool::copyIn(T* poolPtr, const T* const ptr, uint64 nElements, uint64 offset)
{
    if (poolPtr != nullptr)
    {
        poolPtr += offset;
        nElements *= sizeof(T);

        blockList::iterator mapElement = this->usedBlockList_.find(reinterpret_cast<char*>(poolPtr));
        uint64 sizeInBytes = mapElement->second - offset * sizeof(T);

        if (nElements != 0 && nElements <= sizeInBytes)
            sizeInBytes = nElements;

        std::visit([this, poolPtr, ptr, sizeInBytes](const auto& exec)
                    { exec.template memCopy<T, T>(poolPtr, ptr, sizeInBytes, memCopyKind::memCopyHostToDevice); },
                    exec_);
    }
};

template<typename T>
void Foam::fixedSizeMemoryPool::copyOut(T* poolPtr, T* ptr, uint64 nElements, uint64 offset)
{
    if (poolPtr != nullptr)
    {
        poolPtr += offset;
        nElements *= sizeof(T);

        blockList::iterator mapElement = this->usedBlockList_.find(reinterpret_cast<char*>(poolPtr));
        uint64 sizeInBytes = mapElement->second - offset * sizeof(T);

        if (nElements != 0 && nElements <= sizeInBytes)
            sizeInBytes = nElements;

        std::visit([this, ptr, poolPtr, sizeInBytes](const auto& exec)
                    { exec.template memCopy<T, T>(ptr, poolPtr, sizeInBytes, memCopyKind::memCopyDeviceToHost); },
                    exec_);
    }
};

template<typename T>
void Foam::fixedSizeMemoryPool::memSet(T* poolPtr, const T& value, uint64 nElements, uint64 offset)
{
    if (poolPtr != nullptr)
    {
        poolPtr += offset;

        blockList::iterator mapElement = this->usedBlockList_.find(reinterpret_cast<char*>(poolPtr));
        int size = mapElement->second / sizeof(T) - offset;

        if (nElements != 0 && nElements <= static_cast<uint64>(size))
            size = nElements;

        std::visit([this, poolPtr, size, value](const auto& exec)
                    { exec.template memSet<T>(poolPtr, size, value); },
                    exec_);
    }
}

template<typename T>
void Foam::fixedSizeMemoryPool::memCopy(T* tgtPtr, const T* srcPtr, uint64 nElements, uint64 tgtOffset, uint64 srcOffset)
{
    blockList::iterator tgtElement = this->usedBlockList_.find(reinterpret_cast<char*>(tgtPtr));
    if (tgtElement == this->usedBlockList_.end())
    {
        printf("ERROR: no allocated block found at target address %llu!\n", reinterpret_cast<uint64>(tgtPtr));
        return;
    }

    blockList::iterator srcElement = this->usedBlockList_.find(reinterpret_cast<char*>(const_cast<T*>(srcPtr)));
    if (srcElement == this->usedBlockList_.end())
    {
        printf("ERROR: no allocated block found at source address %llu!\n", reinterpret_cast<uint64>(srcPtr));
        return;
    }

    //srcPtr += offset;
    T* srcPtrOffset = const_cast<T*>(srcPtr) + srcOffset;
    tgtPtr += tgtOffset;
    nElements *= sizeof(T);
    uint64 srcSizeInBytes = srcElement->second - srcOffset * sizeof(T);

    if (nElements != 0 && nElements <= srcSizeInBytes)
        srcSizeInBytes = nElements;

    uint64 tgtSizeInBytes = tgtElement->second - tgtOffset * sizeof(T);

    if (tgtSizeInBytes < srcSizeInBytes)
    {
        printf("ERROR: not enough space in target block!\n");
        return;
    }

    std::visit([this, tgtPtr, srcPtrOffset, srcSizeInBytes](const auto& exec)
               { exec.template memCopy<T, T>(tgtPtr, srcPtrOffset, srcSizeInBytes, memCopyKind::memCopyDeviceToDevice); },
               exec_);
}

void Foam::fixedSizeMemoryPool::showAllocated(bool relative)
{
    uint64 offset = 0;
    if (relative)
        offset = reinterpret_cast<uint64>(this->v_);
    for ( blockList::iterator ii = this->usedBlockList_.begin(); ii != this->usedBlockList_.end(); ii++ )
        printf("At address: %15llu,   allocated block of size %15llu bytes.\n", reinterpret_cast<uint64>(ii->first) - offset, ii->second);
    return;
}

void Foam::fixedSizeMemoryPool::showUnallocated(bool relative)
{
    uint64 offset = 0;
    if (relative)
        offset = reinterpret_cast<uint64>(this->v_);
    for ( blockList::iterator ii = this->unusedBlockList_.begin(); ii != this->unusedBlockList_.end(); ii++ )
        printf("At address: %15llu, unallocated block of size %15llu bytes.\n", reinterpret_cast<uint64>(ii->first) - offset, ii->second);

    return;
};

// * * * * * * * * * * * * * Explicit instantiations  * * * * * * * * * * * //

#define makeFixedSizeMemoryPoolFunctions(T)                                                                                  \
template uint64 Foam::fixedSizeMemoryPool::arraySize<T>  (T* poolPtr);                                                       \
template void   Foam::fixedSizeMemoryPool::copyIn<T>     (T* poolPtr, const T* const ptr, uint64 nElements, uint64 offset);  \
template void   Foam::fixedSizeMemoryPool::copyOut<T>    (T* poolPtr, T* ptr, uint64 nElements, uint64 offset);              \
template void   Foam::fixedSizeMemoryPool::memSet<T>     (T* poolPtr, const T& value, uint64 nElements, uint64 offset);      \
template void   Foam::fixedSizeMemoryPool::memCopy<T>    (T* tgtPtr, const T* srcPtr, uint64 nElements, uint64 tgtOffset, uint64 srcOffset); \
template T*     Foam::fixedSizeMemoryPool::allocate<T>   (uint64 size, const T* ptr);                                        \
template void   Foam::fixedSizeMemoryPool::free<T>       (T* ptr);

makeFixedSizeMemoryPoolFunctions(char)
makeFixedSizeMemoryPoolFunctions(Foam::label)
makeFixedSizeMemoryPoolFunctions(Foam::scalar)
makeFixedSizeMemoryPoolFunctions(Foam::vector)
makeFixedSizeMemoryPoolFunctions(Foam::tensor)


// ************************************************************************* //


/*---------------------------------------------------------------------------*\
-------------------------------------------------------------------------------
    Copyright (C) 2023-2024 CINECA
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

#include <cstring>
#include "memCopyKind.H"
#include "fixedSizeMemoryPool.H"
#include "error.H"

namespace Foam
{
    defineTypeNameAndDebug(fixedSizeMemoryPool, 0);
}
// * * * * * * * * * * * * * * * Constructors  * * * * * * * * * * * * * * * //

Foam::fixedSizeMemoryPool::fixedSizeMemoryPool(uint64_t estimatedNumBytes):
    Foam::MemoryPool::MemoryPool(estimatedNumBytes),
    v_(nullptr),
#ifdef have_cuda
    #ifdef have_managed
    exec_(Foam::cudaManagedMemoryPoolExecutor())
    #else
    exec_(Foam::cudaMemoryPoolExecutor())
    #endif
#else
    exec_(Foam::cpuMemoryPoolExecutor())
#endif
{
    if (estimatedNumBytes > 0)
    {
        void* ptr = nullptr;
        std::visit([this, &ptr, estimatedNumBytes](const auto& exec)
                   { ptr = exec.alloc(estimatedNumBytes); },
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
                   { exec.clear(this->v_); },
                   exec_);
    }
};

// * * * * * * * * * * * * * Public Member Functions  * * * * * * * * * * * //

void* Foam::fixedSizeMemoryPool::allocate(uint64_t size, void* ptr)
{
    uint64_t sizeAvailable;

    label memAlignBytes;
    std::visit([this, &memAlignBytes](const auto& exec)
                   { memAlignBytes = exec.memAlignBytes(); },
                   exec_);

    uint64_t sizeAligned = memAlignBytes*((size + memAlignBytes - 1)/memAlignBytes);

    if (!size)
    {
        WarningInFunction<< "Trying to allocate a block of zero size." << nl;
        return nullptr;
    }

    for (blockList::iterator ii=this->unusedBlockList_.begin(); ii!=this->unusedBlockList_.end(); ++ii)
    {
        sizeAvailable = ii->second;
        if (sizeAligned <= sizeAvailable)
        {
            char* head = ii->first;
            this->usedBlockList_.insert(blockPair(head, size));

            DebugInFunction
                << "Allocated block of size "
                << size << " at address "<< reinterpret_cast<uint64_t>(hex) << nl;

            this->unusedBlockList_.erase(head);

            if (sizeAvailable - sizeAligned > 0)
                this->unusedBlockList_.insert(blockPair(head + sizeAligned, sizeAvailable - sizeAligned));

            if (ptr != nullptr)
            {
                std::visit([this, head, ptr, size](const auto& exec)
                    { exec.memCopy((void*)head, ptr, size, memCopyKind::memCopyHostToDevice); },
                    exec_);
            }

            this->allocatedSize_   += sizeAligned;
            this->unallocatedSize_ -= sizeAligned;

            uint64_t totOccupancy = head + sizeAligned - this->v_;

            if (totOccupancy > this->maxOccupancy_)
            {
                this->maxOccupancy_ = totOccupancy;
            }

            return (void*)head;
        }
    }

    FatalErrorInFunction
        << "No large enough block in memory in pool for block size " << size
        << exit(FatalError);

    return nullptr; //avoid return warning
};

// free function
void Foam::fixedSizeMemoryPool::free(void* ptr)
{
    blockList::iterator block = this->usedBlockList_.find(reinterpret_cast<char*>(ptr));

    if (block == this->usedBlockList_.end())
    {
        FatalErrorInFunction
            << "trying to deallocate non-existent block at address "<< reinterpret_cast<uint64_t>(ptr) <<nl;
        return;
    }

    label memAlignBytes;
    std::visit([this, &memAlignBytes](const auto& exec)
                   { memAlignBytes = exec.memAlignBytes(); },
                   exec_);

    uint64_t sizeAligned = memAlignBytes*((block->second + memAlignBytes - 1)/memAlignBytes);

    this->unusedBlockList_.insert(blockPair(block->first, sizeAligned));
    DebugInFunction
        << "Deallocated block of size " << sizeAligned
        << " at address " << reinterpret_cast<uint64_t>(ptr) << nl;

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
uint64_t Foam::fixedSizeMemoryPool::arraySizeInBytes(void* poolPtr)
{
    blockList::iterator mapElement = this->usedBlockList_.find(reinterpret_cast<char*>(poolPtr));
    if (mapElement == this->usedBlockList_.end())
    {
        FatalErrorInFunction<< "No allocated block found at address "<< reinterpret_cast<uint64_t>(poolPtr) << nl;
        return 0;
    }
    return mapElement->second;
};

void Foam::fixedSizeMemoryPool::copyIn(void* poolPtr, void* ptr, uint64_t nElementsInBytes, uint64_t offsetInBytes)
{
    if (poolPtr != nullptr)
    {
        blockList::iterator mapElement = this->usedBlockList_.find(reinterpret_cast<char*>(poolPtr));
        if (mapElement == this->usedBlockList_.end())
        {
            FatalErrorInFunction<< "No allocated block found at address "<< reinterpret_cast<uint64_t>(poolPtr) << nl;
            return;
        }

        poolPtr = (char*)poolPtr + offsetInBytes;

        uint64_t sizeInBytes = mapElement->second - offsetInBytes;

        if (nElementsInBytes != 0 && nElementsInBytes <= sizeInBytes)
            sizeInBytes = nElementsInBytes;

        std::visit([this, poolPtr, ptr, sizeInBytes](const auto& exec)
                    { exec.memCopy(poolPtr, ptr, sizeInBytes, memCopyKind::memCopyHostToDevice); },
                    exec_);
    }
};

void Foam::fixedSizeMemoryPool::copyOut(void* poolPtr, void* ptr, uint64_t nElementsInBytes, uint64_t offsetInBytes)
{
    if (poolPtr != nullptr)
    {
        blockList::iterator mapElement = this->usedBlockList_.find(reinterpret_cast<char*>(poolPtr));
        if (mapElement == this->usedBlockList_.end())
        {
            FatalErrorInFunction<< "No allocated block found at address "<< reinterpret_cast<uint64_t>(poolPtr) << nl;
            return;
        }

        poolPtr = (char*)poolPtr + offsetInBytes;

        uint64_t sizeInBytes = mapElement->second - offsetInBytes;

        if (nElementsInBytes != 0 && nElementsInBytes <= sizeInBytes)
            sizeInBytes = nElementsInBytes;

        std::visit([this, ptr, poolPtr, sizeInBytes](const auto& exec)
                    { exec.memCopy(ptr, poolPtr, sizeInBytes, memCopyKind::memCopyDeviceToHost); },
                    exec_);
    }
};

void Foam::fixedSizeMemoryPool::memSet
(
    void* poolPtr,
    const void* value,
    size_t sizeOfValue,
    uint64_t nElementsInBytes,
    uint64_t offsetInBytes
)
{
    if (poolPtr != nullptr)
    {
        blockList::iterator mapElement = this->usedBlockList_.find(reinterpret_cast<char*>(poolPtr));
        if (mapElement == this->usedBlockList_.end())
        {
            FatalErrorInFunction<< "No allocated block found at address "<< reinterpret_cast<uint64_t>(poolPtr) << nl;
            return;
        }

        poolPtr = (char*)poolPtr + offsetInBytes;

        uint64_t sizeInBytes = mapElement->second - offsetInBytes;

        if (nElementsInBytes != 0 && nElementsInBytes <= static_cast<uint64_t>(sizeInBytes))
            sizeInBytes = nElementsInBytes;

        std::visit([this, poolPtr, sizeInBytes, value, sizeOfValue](const auto& exec)
                    { exec.memSet(poolPtr, sizeInBytes, value, sizeOfValue); },
                    exec_);
    }
}

void Foam::fixedSizeMemoryPool::memSetScalarOne
(
    void* poolPtr,
    uint64_t nElementsInBytes,
    uint64_t offsetInBytes
)
{
    if (poolPtr != nullptr)
    {
        blockList::iterator mapElement = this->usedBlockList_.find(reinterpret_cast<char*>(poolPtr));
        if (mapElement == this->usedBlockList_.end())
        {
            FatalErrorInFunction<< "No allocated block found at address "<< reinterpret_cast<uint64_t>(poolPtr) << nl;
            return;
        }

        poolPtr = (char*)poolPtr + offsetInBytes;

        uint64_t sizeInBytes = mapElement->second - offsetInBytes;

        if (nElementsInBytes != 0 && nElementsInBytes <= static_cast<uint64_t>(sizeInBytes))
            sizeInBytes = nElementsInBytes;

        std::visit([this, poolPtr, sizeInBytes](const auto& exec)
                    { exec.memSetScalarOne(poolPtr, sizeInBytes); },
                    exec_);
    }
}

void Foam::fixedSizeMemoryPool::memSet
(
    void* poolPtr,
    const int value,
    uint64_t nElementsInBytes,
    uint64_t offsetInBytes
)
{
    if (poolPtr != nullptr)
    {
        blockList::iterator mapElement = this->usedBlockList_.find(reinterpret_cast<char*>(poolPtr));
        if (mapElement == this->usedBlockList_.end())
        {
            FatalErrorInFunction<< "No allocated block found at address "<< reinterpret_cast<uint64_t>(poolPtr) << nl;
            return ;
        }

        poolPtr = (char*)poolPtr + offsetInBytes;

        uint64_t sizeInBytes = mapElement->second - offsetInBytes;

        if (nElementsInBytes != 0 && nElementsInBytes <= static_cast<uint64_t>(sizeInBytes))
            sizeInBytes = nElementsInBytes;

        std::visit([this, poolPtr, sizeInBytes, value](const auto& exec)
                    { exec.memSet(poolPtr, sizeInBytes, value); },
                    exec_);
    }
}


void Foam::fixedSizeMemoryPool::memCopy
(
    void* tgtPtr,
    void* srcPtr,
    uint64_t nElementsInBytes,
    uint64_t tgtOffsetInBytes,
    uint64_t srcOffsetInBytes
)
{
    blockList::iterator tgtElement = this->usedBlockList_.find(reinterpret_cast<char*>(tgtPtr));
    if (tgtElement == this->usedBlockList_.end())
    {
        FatalErrorInFunction
            << " No allocated block found at target address " << reinterpret_cast<uint64_t>(tgtPtr) << nl;
        return;
    }

    blockList::iterator srcElement = this->usedBlockList_.find(reinterpret_cast<char*>(srcPtr));
    if (srcElement == this->usedBlockList_.end())
    {
        FatalErrorInFunction
            << " No allocated block found at source address " << reinterpret_cast<uint64_t>(srcPtr) << nl;
        return;
    }

    srcPtr = (char*)srcPtr + srcOffsetInBytes;
    tgtPtr = (char*)tgtPtr + tgtOffsetInBytes;
    uint64_t srcSizeInBytes = srcElement->second - srcOffsetInBytes;

    if (nElementsInBytes != 0 && nElementsInBytes <= srcSizeInBytes)
        srcSizeInBytes = nElementsInBytes;

    uint64_t tgtSizeInBytes = tgtElement->second - tgtOffsetInBytes;

    if (tgtSizeInBytes < srcSizeInBytes)
    {
        FatalErrorInFunction
            << " Not enough space in target block " << nl;
        return;
    }

    std::visit([this, tgtPtr, srcPtr, srcSizeInBytes](const auto& exec)
               { exec.memCopy(tgtPtr, srcPtr, srcSizeInBytes, memCopyKind::memCopyDeviceToDevice); },
               exec_);
}

void Foam::fixedSizeMemoryPool::showAllocated(bool relative)
{
    uint64_t offset = 0;
    if (relative)
        offset = reinterpret_cast<uint64_t>(this->v_);
    for ( blockList::iterator ii = this->usedBlockList_.begin(); ii != this->usedBlockList_.end(); ii++ )
        Info
            << "At address: "<< reinterpret_cast<uint64_t>(ii->first) - offset
            << " allocated block of size " << ii->second << " bytes." << nl;
}

void Foam::fixedSizeMemoryPool::showUnallocated(bool relative)
{
    uint64_t offset = 0;
    if (relative)
        offset = reinterpret_cast<uint64_t>(this->v_);
    for ( blockList::iterator ii = this->unusedBlockList_.begin(); ii != this->unusedBlockList_.end(); ii++ )
        Info
            << "At address: "<< reinterpret_cast<uint64_t>(ii->first) - offset
            << " allocated block of size " << ii->second << " bytes." << nl;
};


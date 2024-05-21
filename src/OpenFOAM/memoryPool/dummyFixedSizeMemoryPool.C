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
#include "dummyFixedSizeMemoryPool.H"
#include "error.H"

namespace Foam
{
    defineTypeNameAndDebug(dummyFixedSizeMemoryPool, 0);
}
// * * * * * * * * * * * * * * * Constructors  * * * * * * * * * * * * * * * //

Foam::dummyFixedSizeMemoryPool::dummyFixedSizeMemoryPool(uint64_t estimatedNumBytes):
    Foam::MemoryPool::MemoryPool(estimatedNumBytes),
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
    Info << "MEMPOOL: using dummy fixed size memory Pool"<<nl;
};

// * * * * * * * * * * * * * * * Destructors  * * * * * * * * * * * * * * * //

Foam::dummyFixedSizeMemoryPool::~dummyFixedSizeMemoryPool()
{
    Info << "MEMPOOL: destroy dummy fixed size memory Pool"<<nl;
};

// * * * * * * * * * * * * * Public Member Functions  * * * * * * * * * * * //

void* Foam::dummyFixedSizeMemoryPool::allocate(uint64_t size, void* ptr)
{
    void* head;
    std::visit([this, &head, size](const auto& exec)
               { head = exec.alloc(size); },
               exec_);
    
    if (ptr != nullptr)
    {
        std::visit([this, head, ptr, size](const auto& exec)
            { exec.memCopy((void*)head, ptr, size, memCopyKind::memCopyHostToDevice); },
            exec_);
    }

    usedBlockList_.insert(blockPair(static_cast<char*>(head),size));
    this->size_ += size;
    this->allocatedSize_ += size;

    uint64_t totOccupancy = 0;
    for (auto &&block : usedBlockList_)
    {
        totOccupancy += block.second;
    }
   
    this->maxOccupancy_ = 
        totOccupancy > this->maxOccupancy_ ? totOccupancy : this->maxOccupancy_;

    return head;

};

// free function
void Foam::dummyFixedSizeMemoryPool::free(void* ptr)
{

    blockList::iterator block = this->usedBlockList_.find(reinterpret_cast<char*>(ptr));

    if (block == this->usedBlockList_.end())
    {
        FatalErrorInFunction
            << "trying to deallocate non-existent block at address "<< reinterpret_cast<uint64_t>(ptr) <<nl; 
        return;
    }

    std::visit([this,&ptr](const auto& exec)
                   { exec.clear(ptr); },
                   exec_);

    uint64_t size = block->second;
    this->unusedBlockList_.insert(blockPair(block->first, size));
    DebugInFunction
        << "Deallocated block of size " << size
        << " at address " << reinterpret_cast<uint64_t>(ptr) << nl;

    this->allocatedSize_   -= size;
    this->size_            -=size;
    this->unallocatedSize_ += size;

    this->usedBlockList_.erase(reinterpret_cast<char*>(ptr));
    block = this->unusedBlockList_.find(reinterpret_cast<char*>(ptr));

    /*// Check if previous empty block is contiguous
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
    }*/
};

// Returns size of array (in bytes if type not specified)
uint64_t Foam::dummyFixedSizeMemoryPool::arraySizeInBytes(void* poolPtr)
{
    blockList::iterator mapElement = this->usedBlockList_.find(reinterpret_cast<char*>(poolPtr));
    if (mapElement == this->usedBlockList_.end())
    {
        FatalErrorInFunction<< "No allocated block found at address "<< reinterpret_cast<uint64_t>(poolPtr) << nl;
        return 0;
    }
    return mapElement->second;
};

void Foam::dummyFixedSizeMemoryPool::copyIn(void* poolPtr, void* ptr, uint64_t nElementsInBytes, uint64_t offsetInBytes)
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

        if (nElementsInBytes != 0 && nElementsInBytes <= sizeInBytes)
            sizeInBytes = nElementsInBytes;
        
        std::visit([this, poolPtr, ptr, sizeInBytes](const auto& exec)
                    { exec.memCopy(poolPtr, ptr, sizeInBytes, memCopyKind::memCopyHostToDevice); },
                    exec_);
    }
};

void Foam::dummyFixedSizeMemoryPool::copyOut(void* poolPtr, void* ptr, uint64_t nElementsInBytes, uint64_t offsetInBytes)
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

        if (nElementsInBytes != 0 && nElementsInBytes <= sizeInBytes)
            sizeInBytes = nElementsInBytes;

        std::visit([this, ptr, poolPtr, sizeInBytes](const auto& exec)
                    { exec.memCopy(ptr, poolPtr, sizeInBytes, memCopyKind::memCopyDeviceToHost); },
                    exec_);
    }
};

void Foam::dummyFixedSizeMemoryPool::memSet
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
            return ;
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

void Foam::dummyFixedSizeMemoryPool::memSetScalarOne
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
            return ;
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

void Foam::dummyFixedSizeMemoryPool::memSet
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
            return;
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


void Foam::dummyFixedSizeMemoryPool::memCopy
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

void Foam::dummyFixedSizeMemoryPool::showAllocated(bool relative)
{
    uint64_t offset = 0;
    if (relative)
        offset = reinterpret_cast<uint64_t>(this->v_);
    for ( blockList::iterator ii = this->usedBlockList_.begin(); ii != this->usedBlockList_.end(); ii++ )
        Info
            << "At address: "<< reinterpret_cast<uint64_t>(ii->first) - offset 
            << " allocated block of size " << ii->second << " bytes." << nl;

}

void Foam::dummyFixedSizeMemoryPool::showUnallocated(bool relative)
{
    uint64_t offset = 0;
    if (relative)
        offset = reinterpret_cast<uint64_t>(this->v_);
    for ( blockList::iterator ii = this->unusedBlockList_.begin(); ii != this->unusedBlockList_.end(); ii++ )
        Info
            << "At address: "<< reinterpret_cast<uint64_t>(ii->first) - offset 
            << " allocated block of size " << ii->second << " bytes." << nl;

};


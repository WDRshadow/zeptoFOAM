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
        int err = cudaMalloc((void **) &this->v_, estimatedNumBytes);
        if (err != 0)
        {
            FatalErrorInFunction << "ERROR: cudaMalloc returned " << err << abort(FatalError);
        }
        this->size_ = estimatedNumBytes;
        this->tip_ = this->v_;
    }
    this->unusedBlockList_.insert(blockPair(this->v_, this->size_));
};

// * * * * * * * * * * * * * Public Member Functions  * * * * * * * * * * * //

// Push function
template<typename T>
T* Foam::cudaMemoryPool::allocate(uint64 size, T* ptr)
{
    uint64 sizeAvailable;
    size *= sizeof(T);
    for ( blockList::iterator ii = this->unusedBlockList_.begin(); ii != this->unusedBlockList_.end(); ii++ )
    {
        sizeAvailable = ii->second;
        if (size <= sizeAvailable)
        {
            char* head = ii->first;
            this->usedBlockList_.insert(blockPair(head, size));
            this->unusedBlockList_.erase(head);
            if (sizeAvailable - size > 0)
                this->unusedBlockList_.insert(blockPair(head + size, sizeAvailable - size));
            if (ptr != nullptr)
                cudaMemcpy( (void*) head, (const void*) ptr, (size_t) size, cudaMemcpyHostToDevice );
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
        return;
    this->unusedBlockList_.insert(blockPair(block->first, block->second));
    this->usedBlockList_.erase((char*) ptr);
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

// Push function
template<typename T>
T* Foam::cudaMemoryPool::push(word name, uint64 size, T* ptr)
{
    T* tmp = this->allocate<T>(size, ptr);
    poolArray sizeAndAddress = { (uint64) tmp, size*sizeof(T), false };
    this->memMap_.insert(std::pair<word, poolArray>(name, sizeAndAddress));
    return tmp;
};

// Create alias at position originPtr in the memory pool
template<typename T>
T* Foam::cudaMemoryPool::createAlias(word name, uint64 size, T* originPtr, T* ptr)
{
    uint64 sizeInBytes = sizeof(T)*size;
    T* tmp = (T*) originPtr;
    poolArray sizeAndAddress = { (uint64) tmp, sizeInBytes, true };
    this->memMap_.insert(std::pair<word, poolArray>(name, sizeAndAddress));
    if (ptr != nullptr)
    {
        int err = cudaMemcpy( (void*) tmp, (const void*) ptr, (size_t) sizeInBytes, cudaMemcpyHostToDevice );
        if (err != 0) FatalErrorInFunction << "ERROR: cudaMemcpy returned " << err << abort(FatalError);
    }
    return tmp;
};

// Create alias  at position ptr(originName)+offset
template<typename T>
T* Foam::cudaMemoryPool::createAlias(word name, uint64 size, word originName, uint64 offset, T* ptr)
{
    T* originPtr = this->ptr<T>(originName) + offset;
    return this->createAlias<T>(name, size, originPtr, ptr);
};

// Pop function
void Foam::cudaMemoryPool::pop(word name)
{
    std::map<word, poolArray>::iterator mapElement = this->memMap_.find(name);
    if (mapElement == this->memMap_.end())
    {
        Info << "ERROR: key " << name << " not found!" << nl;
        return;
    }
    if (mapElement->second.isAlias)
        this->memMap_.erase(name);
    else
    {
        this->free<char>((char*) mapElement->second.ptr);
        this->memMap_.erase(name);
    }
    return;
};

// Returns size of array (in bytes if type not specified)
template<typename T>
uint64 Foam::cudaMemoryPool::arraySize(word name)
{
    std::map<word, poolArray>::iterator mapElement = this->memMap_.find(name);
    if (mapElement == this->memMap_.end())
    {
        Info << "ERROR: key " << name << " not found!" << nl;
        return 0;
    }
    return mapElement->second.size / sizeof(T);
};

// Returns pointer to array
template<typename T>
T* Foam::cudaMemoryPool::ptr(word name)
{
    std::map<word, poolArray>::iterator mapElement = this->memMap_.find(name);
    if (mapElement == this->memMap_.end())
    {
        Info << "ERROR: key " << name << " not found!" << nl;
        return 0;
    }
    return (T*) mapElement->second.ptr;
};

// Copies data in pool
template<typename T>
void Foam::cudaMemoryPool::copyIn(word name, T* ptr, uint64 nElements, uint64 offset)
{
    T* tmp = Foam::cudaMemoryPool::ptr<T>(name);
    if (tmp != nullptr)
    {
        tmp += offset;
        nElements *= sizeof(T);
        std::map<word, poolArray>::iterator mapElement = this->memMap_.find(name);
        uint64 sizeInBytes = mapElement->second.size - offset * sizeof(T);
        if (nElements != 0 && nElements <= sizeInBytes) sizeInBytes = nElements;
        int err = cudaMemcpy( (void*) tmp, (const void*) ptr, (size_t) sizeInBytes, cudaMemcpyHostToDevice );
        if (err != 0) FatalErrorInFunction << "ERROR: cudaMemcpy returned " << err << abort(FatalError);
    }
    return;
};

// Copies data from pool
template<typename T>
void Foam::cudaMemoryPool::copyOut(word name, T* ptr, uint64 nElements, uint64 offset)
{
    T* tmp = Foam::cudaMemoryPool::ptr<T>(name);
    if (tmp != nullptr)
    {
        tmp += offset;
        nElements *= sizeof(T);
        std::map<word, poolArray>::iterator mapElement = this->memMap_.find(name);
        uint64 sizeInBytes = mapElement->second.size - offset * sizeof(T);
        if (nElements != 0 && nElements <= sizeInBytes) sizeInBytes = nElements;
        int err = cudaMemcpy( (void*) ptr, (const void*) tmp, (size_t) sizeInBytes, cudaMemcpyDeviceToHost );
        if (err != 0) FatalErrorInFunction << "ERROR: cudaMemcpy returned " << err << abort(FatalError);
    }
    return;
};

// Set the memory to a value for each byte of specified memory
template<typename T>
void Foam::cudaMemoryPool::memSet(word name, T& value, uint64 nElements, uint64 offset)
{
    T* tmp = Foam::cudaMemoryPool::ptr<T>(name);
    if (tmp != nullptr)
    {
        tmp += offset;
        std::map<word, poolArray>::iterator mapElement = this->memMap_.find(name);
        int size = mapElement->second.size / sizeof(T) - offset;
        if (nElements != 0 && nElements <= size) size = nElements;
        cudaKernels::memSet(size, (int) sizeof(T), (char*) tmp, (const char*) &value);
    }
    return;
}

// Copies data in pool
template<typename T>
void Foam::cudaMemoryPool::copyIn(T* poolPtr, T* ptr, uint64 nElements, uint64 offset)
{
    if (poolPtr != nullptr)
    {
        poolPtr += offset;
        nElements *= sizeof(T);
        blockList::iterator mapElement = this->usedBlockList_.find((char*) poolPtr);
        uint64 sizeInBytes = mapElement->second - offset * sizeof(T);
        if (nElements != 0 && nElements <= sizeInBytes) sizeInBytes = nElements;
        int err = cudaMemcpy( (void*) poolPtr, (const void*) poolPtr, (size_t) sizeInBytes, cudaMemcpyHostToDevice );
        if (err != 0) FatalErrorInFunction << "ERROR: cudaMemcpy returned " << err << abort(FatalError);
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
        blockList::iterator mapElement = this->usedBlockList_.find((char*) poolPtr);
        uint64 sizeInBytes = mapElement->second - offset * sizeof(T);
        if (nElements != 0 && nElements <= sizeInBytes) sizeInBytes = nElements;
        int err = cudaMemcpy( (void*) ptr, (const void*) poolPtr, (size_t) sizeInBytes, cudaMemcpyDeviceToHost );
        if (err != 0) FatalErrorInFunction << "ERROR: cudaMemcpy returned " << err << abort(FatalError);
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
        blockList::iterator mapElement = this->usedBlockList_.find((char*) poolPtr);
        int size = mapElement->second / sizeof(T) - offset;
        if (nElements != 0 && nElements <= size) size = nElements;
        cudaKernels::memSet(size, (int) sizeof(T), (char*) poolPtr, (const char*) &value);
    }
    return;
}

// * * * * * * * * * * * * * Explicit instantiations  * * * * * * * * * * * //

#define makecudaMemoryPoolFunctions(T)                                                                                \
template T*     Foam::cudaMemoryPool::push<T>       (word name, uint64 size, T* ptr);                                 \
template T*     Foam::cudaMemoryPool::createAlias<T>(word name, uint64 size, T* originPtr, T* ptr);                   \
template T*     Foam::cudaMemoryPool::createAlias<T>(word name, uint64 size, word originName, uint64 offset, T* ptr); \
template uint64 Foam::cudaMemoryPool::arraySize<T>  (word name);                                                      \
template T*     Foam::cudaMemoryPool::ptr<T>        (word name);                                                      \
template void   Foam::cudaMemoryPool::copyIn<T>     (word name, T* ptr, uint64 nElements, uint64 offset);             \
template void   Foam::cudaMemoryPool::copyOut<T>    (word name, T* ptr, uint64 nElements, uint64 offset);             \
template void   Foam::cudaMemoryPool::memSet<T>     (word name, T& value, uint64 nElements, uint64 offset);           \
template void   Foam::cudaMemoryPool::copyIn<T>     (T* poolPtr, T* ptr, uint64 nElements, uint64 offset);            \
template void   Foam::cudaMemoryPool::copyOut<T>    (T* poolPtr, T* ptr, uint64 nElements, uint64 offset);            \
template void   Foam::cudaMemoryPool::memSet<T>     (T* poolPtr, T& value, uint64 nElements, uint64 offset);          \
template T*     Foam::cudaMemoryPool::allocate<T>   (uint64 size, T* ptr);                                            \
template void   Foam::cudaMemoryPool::free<T>       (T* ptr);

makecudaMemoryPoolFunctions(char)
makecudaMemoryPoolFunctions(Foam::label)
makecudaMemoryPoolFunctions(Foam::scalar)
makecudaMemoryPoolFunctions(Foam::vector)

// ************************************************************************* //
#endif

// ************************************************************************* //

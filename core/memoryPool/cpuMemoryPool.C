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
        this->tip_ = this->v_;
    }
    this->unusedBlockList_.insert(blockPair(this->v_, this->size_));
};

// * * * * * * * * * * * * * Public Member Functions  * * * * * * * * * * * //

// Push function
template<typename T>
T* Foam::cpuMemoryPool::allocate(uint64 size, T* ptr)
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
                memcpy( (void*) head, (const void*) ptr, (size_t) size );
            return (T*) head;
        }
    }
    Info << "ERROR: no large enough block in memory in pool!" << nl;
    return nullptr;
};

// free function
template<typename T>
void Foam::cpuMemoryPool::free(T* ptr)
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
T* Foam::cpuMemoryPool::push(word name, uint64 size, T* ptr)
{
    uint64 sizeInBytes = sizeof(T)*size;
    this->allocatedSize_ += sizeInBytes;
    if (this->allocatedSize_ > this->size_)
    {
        Info << "ERROR: not enough memory in pool!" << nl;
        this->allocatedSize_ -= sizeInBytes;
        return nullptr;
    }
    T* tmp = (T*) this->tip_;
    poolArray sizeAndAddress = { (uint64) tmp, sizeInBytes, false };
    this->memMap_.insert(std::pair<word, poolArray>(name, sizeAndAddress));
    this->tip_ += sizeInBytes;
    if (ptr != nullptr) memcpy( (void*) tmp, (const void*) ptr, (size_t) sizeInBytes );
    return tmp;
};

// Create alias at position originPtr in the memory pool
template<typename T>
T* Foam::cpuMemoryPool::createAlias(word name, uint64 size, T* originPtr, T* ptr)
{
    uint64 sizeInBytes = sizeof(T)*size;
    T* tmp = (T*) originPtr;
    poolArray sizeAndAddress = { (uint64) tmp, sizeInBytes, true };
    this->memMap_.insert(std::pair<word, poolArray>(name, sizeAndAddress));
    if (ptr != nullptr) memcpy( (void*) tmp, (const void*) ptr, (size_t) sizeInBytes );
    return tmp;
};

// Create alias  at position ptr(originName)+offset
template<typename T>
T* Foam::cpuMemoryPool::createAlias(word name, uint64 size, word originName, uint64 offset, T* ptr)
{
    T* originPtr = this->ptr<T>(name) + offset;
    return this->createAlias<T>(name, size, originPtr, ptr);
};

// Pop function
void Foam::cpuMemoryPool::pop(word name)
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
        std::map<word, poolArray>::iterator ii;
        std::map<word, poolArray>::iterator last   = this->memMap_.begin();
        std::map<word, poolArray>::iterator ii_end = this->memMap_.end();
        for ( ii = last; ii != ii_end; ii++ )
            if( ii->second.ptr > last->second.ptr )
                last == ii;
        if (name == last->first)
        {
            this->tip_ -= last->second.size;
            this->allocatedSize_ -= last->second.size;
            this->memMap_.erase(name);
        }
        else
        {
            Info << "WARNING: " << name << " is not the last element." << nl;
        }
    }
    return;
};

// Returns size of array (in bytes if type not specified)
template<typename T>
uint64 Foam::cpuMemoryPool::arraySize(word name)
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
T* Foam::cpuMemoryPool::ptr(word name)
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
void Foam::cpuMemoryPool::copyIn(word name, T* ptr, uint64 nElements, uint64 offset)
{
    T* tmp = Foam::cpuMemoryPool::ptr<T>(name);
    if (tmp != nullptr)
    {
        tmp += offset;
        nElements *= sizeof(T);
        std::map<word, poolArray>::iterator mapElement = this->memMap_.find(name);
        uint64 sizeInBytes = mapElement->second.size - offset * sizeof(T);
        if (nElements != 0 && nElements <= sizeInBytes) sizeInBytes = nElements;
        memcpy( (void*) tmp, (const void*) ptr, (size_t) sizeInBytes );
    }
    return;
};

// Copies data from pool
template<typename T>
void Foam::cpuMemoryPool::copyOut(word name, T* ptr, uint64 nElements, uint64 offset)
{
    T* tmp = Foam::cpuMemoryPool::ptr<T>(name);
    if (tmp != nullptr)
    {
        tmp += offset;
        nElements *= sizeof(T);
        std::map<word, poolArray>::iterator mapElement = this->memMap_.find(name);
        uint64 sizeInBytes = mapElement->second.size - offset * sizeof(T);
        if (nElements != 0 && nElements <= sizeInBytes) sizeInBytes = nElements;
        memcpy( (void*) ptr, (const void*) tmp, (size_t) sizeInBytes );
    }
    return;
};

// Set the memory to a value for each byte of specified memory
template<typename T>
void Foam::cpuMemoryPool::memSet(word name, T& value, uint64 nElements, uint64 offset)
{
    T* tmp = Foam::cpuMemoryPool::ptr<T>(name);
    if (tmp != nullptr)
    {
        tmp += offset;
        std::map<word, poolArray>::iterator mapElement = this->memMap_.find(name);
        int size = mapElement->second.size / sizeof(T) - offset;
        if (nElements != 0 && nElements <= size) size = nElements;
        std::fill_n(tmp, size, value);
    }
    return;
}


// * * * * * * * * * * * * * Explicit instantiations  * * * * * * * * * * * //

// Push function
template char*         Foam::cpuMemoryPool::push<char>        (word name, uint64 size, char*   ptr);
template Foam::label*  Foam::cpuMemoryPool::push<Foam::label> (word name, uint64 size, label*  ptr);
template Foam::scalar* Foam::cpuMemoryPool::push<Foam::scalar>(word name, uint64 size, scalar* ptr);
template Foam::vector* Foam::cpuMemoryPool::push<Foam::vector>(word name, uint64 size, vector* ptr);

// Create alias at position originPtr in the memory pool
template char*         Foam::cpuMemoryPool::createAlias<char>        (word name, uint64 size, char*   originPtr, char*   ptr);
template Foam::label*  Foam::cpuMemoryPool::createAlias<Foam::label> (word name, uint64 size, label*  originPtr, label*  ptr);
template Foam::scalar* Foam::cpuMemoryPool::createAlias<Foam::scalar>(word name, uint64 size, scalar* originPtr, scalar* ptr);
template Foam::vector* Foam::cpuMemoryPool::createAlias<Foam::vector>(word name, uint64 size, vector* originPtr, vector* ptr);

// Create alias  at position ptr(originName)+offset
template char*         Foam::cpuMemoryPool::createAlias<char>        (word name, uint64 size, word originName, uint64 offset, char*   ptr);
template Foam::label*  Foam::cpuMemoryPool::createAlias<Foam::label> (word name, uint64 size, word originName, uint64 offset, label*  ptr);
template Foam::scalar* Foam::cpuMemoryPool::createAlias<Foam::scalar>(word name, uint64 size, word originName, uint64 offset, scalar* ptr);
template Foam::vector* Foam::cpuMemoryPool::createAlias<Foam::vector>(word name, uint64 size, word originName, uint64 offset, vector* ptr);

// Returns size of array (in bytes if type not specified)
template uint64 Foam::cpuMemoryPool::arraySize<char>        (word name);
template uint64 Foam::cpuMemoryPool::arraySize<Foam::label> (word name);
template uint64 Foam::cpuMemoryPool::arraySize<Foam::scalar>(word name);
template uint64 Foam::cpuMemoryPool::arraySize<Foam::vector>(word name);

// Returns pointer to array
template char*         Foam::cpuMemoryPool::ptr<char>        (word name);
template Foam::label*  Foam::cpuMemoryPool::ptr<Foam::label> (word name);
template Foam::scalar* Foam::cpuMemoryPool::ptr<Foam::scalar>(word name);
template Foam::vector* Foam::cpuMemoryPool::ptr<Foam::vector>(word name);

// Copies data in pool
template void Foam::cpuMemoryPool::copyIn<char>        (word name, char*   ptr, uint64 nElements, uint64 offset);
template void Foam::cpuMemoryPool::copyIn<Foam::label> (word name, label*  ptr, uint64 nElements, uint64 offset);
template void Foam::cpuMemoryPool::copyIn<Foam::scalar>(word name, scalar* ptr, uint64 nElements, uint64 offset);
template void Foam::cpuMemoryPool::copyIn<Foam::vector>(word name, vector* ptr, uint64 nElements, uint64 offset);

// Copies data from pool
template void Foam::cpuMemoryPool::copyOut<char>        (word name, char*   ptr, uint64 nElements, uint64 offset);
template void Foam::cpuMemoryPool::copyOut<Foam::label> (word name, label*  ptr, uint64 nElements, uint64 offset);
template void Foam::cpuMemoryPool::copyOut<Foam::scalar>(word name, scalar* ptr, uint64 nElements, uint64 offset);
template void Foam::cpuMemoryPool::copyOut<Foam::vector>(word name, vector* ptr, uint64 nElements, uint64 offset);

// Set the memory to a value for each byte of specified memory
template void Foam::cpuMemoryPool::memSet<char>        (word name, char&   value, uint64 nElements, uint64 offset);
template void Foam::cpuMemoryPool::memSet<Foam::label> (word name, label&  value, uint64 nElements, uint64 offset);
template void Foam::cpuMemoryPool::memSet<Foam::scalar>(word name, scalar& value, uint64 nElements, uint64 offset);
template void Foam::cpuMemoryPool::memSet<Foam::vector>(word name, vector& value, uint64 nElements, uint64 offset);

template char* Foam::cpuMemoryPool::allocate<char>(uint64 size, char* ptr);
template Foam::label* Foam::cpuMemoryPool::allocate<Foam::label>(uint64 size, Foam::label* ptr);
template Foam::scalar* Foam::cpuMemoryPool::allocate<Foam::scalar>(uint64 size, Foam::scalar* ptr);
template Foam::vector* Foam::cpuMemoryPool::allocate<>(uint64 size, Foam::vector* ptr);

template void Foam::cpuMemoryPool::free<char>(char* ptr);
template void Foam::cpuMemoryPool::free<Foam::label>(Foam::label* ptr);
template void Foam::cpuMemoryPool::free<Foam::scalar>(Foam::scalar* ptr);
template void Foam::cpuMemoryPool::free<Foam::vector>(Foam::vector* ptr);


// ************************************************************************* //

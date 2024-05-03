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
#include "umpireMemoryPool.H"

/* Null, because instance will be initialized on demand. */
Foam::umpireMemoryPool* Foam::umpireMemoryPool::instance = 0;

Foam::umpireMemoryPool* Foam::umpireMemoryPool::getInstance(uint64 estimatedNumBytes)
{
    if (instance == 0)
    {
        instance = new umpireMemoryPool(estimatedNumBytes);
    }
    return instance;
}

Foam::umpireMemoryPool* Foam::umpireMemoryPool::getInstance()
{
    return instance;
}

// * * * * * * * * * * * * * * * Constructors  * * * * * * * * * * * * * * * //

Foam::umpireMemoryPool::umpireMemoryPool(uint64 estimatedNumBytes):
    Foam::MemoryPool::MemoryPool(),
    rm_(umpire::ResourceManager::getInstance()),
    inspector_()
{
#ifdef have_cuda
        auto allocator = rm_.getAllocator("DEVICE");
        auto hostAllocator = rm_.getAllocator("HOST"); //"PINNED" probably pinned can't be used with registerAllocation
#else
        auto allocator = rm_.getAllocator("HOST");
        auto hostAllocator = rm_.getAllocator("HOST");
#endif

    const size_t initial_size = estimatedNumBytes > 0 ? estimatedNumBytes : 1024ul*1024*1024; //1Gb
    const size_t min_block_size = 1024*1024; //1Mb

    allocator_ = rm_.makeAllocator<umpire::strategy::DynamicPoolList>("dynamic_pool",allocator,
                                                                        initial_size, /*default 512 Mb*/
                                                                        min_block_size); /*default 1Mb*/
                                                                        
    tmpAllocator_ = rm_.makeAllocator<umpire::strategy::DynamicPoolList>("tmp_dynamic_pool", hostAllocator);
    st_ = new umpire::strategy::DynamicPoolList("strategy",hostAllocator.getId(),hostAllocator);

};

// * * * * * * * * * * * * * * * Destructors  * * * * * * * * * * * * * * * //

Foam::umpireMemoryPool::~umpireMemoryPool()
{};

// * * * * * * * * * * * * * Public Member Functions  * * * * * * * * * * * //

template<typename T>
T* Foam::umpireMemoryPool::allocate(uint64 size, const T* ptr)
{
    size *= sizeof(T);

    if (!size)
    {
        Info << "WARNING: trying to allocate a block of zero size." << nl;
        return nullptr;
    }

    T* poolPtr = reinterpret_cast<T*>(this->allocator_.allocate(size));

    if (ptr != nullptr)
    {
        inspector_.registerAllocation((void*)ptr,size,st_);
        this->rm_.copy(poolPtr,(void*)ptr,size);
        inspector_.deregisterAllocation((void*)ptr,st_);
    }

    // update max occupancy
    const uint64 allocatedSizeInBytes = this->allocatedSize();
    if (allocatedSizeInBytes > this->maxOccupancy_) this->maxOccupancy_ = allocatedSizeInBytes;

    return poolPtr;

};

void* Foam::umpireMemoryPool::allocate(uint64 sizeInBytes, void* ptr)
{

    if (!sizeInBytes)
    {
        Info << "WARNING: trying to allocate a block of zero size." << nl;
        return nullptr;
    }

    void* poolPtr = this->allocator_.allocate(sizeInBytes);

    if (ptr != nullptr)
    {
        inspector_.registerAllocation(ptr, sizeInBytes, st_);
        this->rm_.copy(poolPtr, ptr, sizeInBytes);
        inspector_.deregisterAllocation(ptr, st_);
    }

    // update max occupancy
    const uint64 allocatedSizeInBytes = this->allocatedSize();
    if (allocatedSizeInBytes > this->maxOccupancy_) this->maxOccupancy_ = allocatedSizeInBytes;

    return poolPtr;

};

// free function
template<typename T>
void Foam::umpireMemoryPool::free(T* ptr)
{
    this->rm_.findAllocationRecord(ptr);
    this->allocator_.deallocate(ptr);
};

void Foam::umpireMemoryPool::free(void* ptr)
{
    this->rm_.findAllocationRecord(ptr);
    this->allocator_.deallocate(ptr);
};

template<typename T>
uint64 Foam::umpireMemoryPool::arraySizeInBytes(T* poolPtr)
{
    this->rm_.findAllocationRecord(poolPtr);
    return this->allocator_.getSize(poolPtr);
};

uint64 Foam::umpireMemoryPool::arraySizeInBytes(void* poolPtr)
{
    this->rm_.findAllocationRecord(poolPtr);
    return this->allocator_.getSize(poolPtr);
};

template<typename T>
void Foam::umpireMemoryPool::copyIn(T* poolPtr, const T* const ptr, uint64 nElements, uint64 offset)
{
    if (poolPtr != nullptr)
    {
        rm_.findAllocationRecord(poolPtr);
        uint64 sizeInBytes = allocator_.getSize(poolPtr);

        poolPtr += offset;
        nElements *= sizeof(T);

        sizeInBytes -= offset * sizeof(T);
        if (nElements != 0 && nElements <= sizeInBytes)
            sizeInBytes = nElements;

        // workaround: umpire does not support copies between non umpire pointers
        inspector_.registerAllocation((void*)ptr,sizeInBytes,st_);

        this->rm_.copy(poolPtr,(void*)ptr,sizeInBytes);

        inspector_.deregisterAllocation((void*)ptr,st_);

    }
};

void Foam::umpireMemoryPool::copyIn(void* poolPtr, void* ptr, uint64 nElementsInBytes, uint64 offsetInBytes)
{
    if (poolPtr != nullptr)
    {
        rm_.findAllocationRecord(poolPtr);
        uint64 sizeInBytes = allocator_.getSize(poolPtr);

        poolPtr =  (char*) poolPtr + offsetInBytes;

        sizeInBytes -= offsetInBytes;
        if (nElementsInBytes != 0 && nElementsInBytes <= sizeInBytes)
            sizeInBytes = nElementsInBytes;

        // workaround: umpire does not support copies between non umpire pointers
        inspector_.registerAllocation(ptr, sizeInBytes, st_);

        this->rm_.copy(poolPtr, ptr, sizeInBytes);

        inspector_.deregisterAllocation(ptr, st_);
    }
};

template<typename T>
void Foam::umpireMemoryPool::copyOut(T* poolPtr, T* ptr, uint64 nElements, uint64 offset)
{
    if (poolPtr != nullptr)
    {
        rm_.findAllocationRecord(poolPtr);
        uint64 sizeInBytes = allocator_.getSize(poolPtr);

        poolPtr += offset;
        nElements *= sizeof(T);

        sizeInBytes -= offset * sizeof(T);

        if (nElements != 0 && nElements <= sizeInBytes)
            sizeInBytes = nElements;

        inspector_.registerAllocation((void*)ptr,sizeInBytes,st_);

        this->rm_.copy((void*)ptr,poolPtr,sizeInBytes);


        inspector_.deregisterAllocation((void*)ptr,st_);
    }
};

void Foam::umpireMemoryPool::copyOut(void* poolPtr, void* ptr, uint64 nElementsInBytes, uint64 offsetInBytes)
{
    if (poolPtr != nullptr)
    {
        rm_.findAllocationRecord(poolPtr);
        uint64 sizeInBytes = allocator_.getSize(poolPtr);

        poolPtr = (char*)poolPtr + offsetInBytes;

        sizeInBytes -= offsetInBytes;

        if (nElementsInBytes != 0 && nElementsInBytes <= sizeInBytes)
            sizeInBytes = nElementsInBytes;

        inspector_.registerAllocation(ptr, sizeInBytes, st_);

        this->rm_.copy(ptr, poolPtr, sizeInBytes);


        inspector_.deregisterAllocation(ptr, st_);
    }
};


template<typename T>
void Foam::umpireMemoryPool::memSet(T* poolPtr, const T& value, uint64 nElements, uint64 offset)
{
    if (poolPtr != nullptr)
    {
        this->rm_.findAllocationRecord(poolPtr);
        uint64 size = allocator_.getSize(poolPtr)/sizeof(T) - offset;

        poolPtr += offset;
        if (nElements != 0 && nElements <= static_cast<uint64>(size))
            size = nElements;
        /*
        T* tmpPtr =(T*)tmpAllocator_.allocate(sizeof(T));
        *tmPtr= value;
        this->rm_.copy(poolPtr,tmpPtr,sizeof(T));
        trova modo di copiare il primo elemento del pool sul resto
        this->tmpAllocator_.deallocate(tmpPtr);
        */
        T* tmpPtr =(T*)tmpAllocator_.allocate(size*sizeof(T));

        //to avoid double copy maybe represent value as int?
        for (size_t i = 0; i < size; i++)
        {
            tmpPtr[i]= value;
        }

       this->rm_.copy(poolPtr,tmpPtr,size*sizeof(T));

       this->tmpAllocator_.deallocate(tmpPtr);
        //this->rm_.memset(poolPtr,value,size); // does not work with anything but int
    }
};


void Foam::umpireMemoryPool::memSet
(
    void* poolPtr,
    const void* value,
    size_t sizeOfValue,
    uint64 nElementsInBytes,
    uint64 offsetInBytes
)
{
    if (poolPtr != nullptr)
    {
        this->rm_.findAllocationRecord(poolPtr);
        uint64 size = allocator_.getSize(poolPtr) - offsetInBytes;

        poolPtr = (char*)poolPtr + offsetInBytes;
        if (nElementsInBytes != 0 && nElementsInBytes <= static_cast<uint64>(size))
            size = nElementsInBytes;
        /*
        T* tmpPtr =(T*)tmpAllocator_.allocate(sizeof(T));
        *tmPtr= value;
        this->rm_.copy(poolPtr,tmpPtr,sizeof(T));
        trova modo di copiare il primo elemento del pool sul resto
        this->tmpAllocator_.deallocate(tmpPtr);
        */

        //-- workaround to delete type info in function --//
        char* tmpPtr = (char*)tmpAllocator_.allocate(size);
        char* tmpValue = (char*)value;
        for (size_t i = 0; i < size; i+=sizeOfValue)
        {
            for (size_t j = 0; j < sizeOfValue; j++ )
            {
                tmpPtr[i+j] = tmpValue[j];                
            } 
        }
        // -------------------------------------------//
       this->rm_.copy(poolPtr, (void*)tmpPtr, size);

       this->tmpAllocator_.deallocate(tmpPtr);
       //this->rm_.memset(poolPtr,value,size); // does not work with anything but int
    }
};

template<typename T>
void Foam::umpireMemoryPool::memCopy(T* tgtPtr, const T* srcPtr, uint64 nElements,  uint64 tgtOffset, uint64 srcOffset)
{
    //check if allocation record associated with an tgtPtr and srcPtr exist
    this->rm_.findAllocationRecord(tgtPtr);
    this->rm_.findAllocationRecord(const_cast<T*>(srcPtr));
    uint64 srcSizeInBytes = this->allocator_.getSize(const_cast<T*>(srcPtr)) - srcOffset * sizeof(T);
    uint64 tgtSizeInBytes = this->allocator_.getSize(tgtPtr) -  tgtOffset * sizeof(T);

    srcPtr += srcOffset;
    tgtPtr += tgtOffset;
    nElements *= sizeof(T);

    if (nElements != 0 && nElements <= srcSizeInBytes)
        srcSizeInBytes = nElements;


    if (tgtSizeInBytes < srcSizeInBytes)
    {
        printf("ERROR: not enough space in target block!\n");
        return;
    }

    rm_.copy(tgtPtr,const_cast<T*>(srcPtr),srcSizeInBytes);
};

void Foam::umpireMemoryPool::memCopy(
    void* tgtPtr,
    void* srcPtr,
    uint64 nElementsInBytes,
    uint64 tgtOffsetInBytes,
    uint64 srcOffsetInBytes
)
{
    //check if allocation record associated with an tgtPtr and srcPtr exist
    this->rm_.findAllocationRecord(tgtPtr);
    this->rm_.findAllocationRecord(srcPtr);
    uint64 srcSizeInBytes = this->allocator_.getSize(srcPtr) - srcOffsetInBytes;
    uint64 tgtSizeInBytes = this->allocator_.getSize(tgtPtr) -  tgtOffsetInBytes;

    srcPtr = (char*)srcPtr + srcOffsetInBytes;
    tgtPtr = (char*)tgtPtr + tgtOffsetInBytes;

    if (nElementsInBytes != 0 && nElementsInBytes <= srcSizeInBytes)
        srcSizeInBytes = nElementsInBytes;


    if (tgtSizeInBytes < srcSizeInBytes)
    {
        printf("ERROR: not enough space in target block!\n");
        return;
    }

    rm_.copy(tgtPtr,srcPtr,srcSizeInBytes);
}

// * * * * * * * * * * * * * Explicit instantiations  * * * * * * * * * * * //

#define makeUmpireMemoryPoolFunctions(T)                                                                                  \
template uint64 Foam::umpireMemoryPool::arraySizeInBytes<T>  (T* poolPtr);                                                       \
template void   Foam::umpireMemoryPool::copyIn<T>     (T* poolPtr, const T* const ptr, uint64 nElements, uint64 offset);  \
template void   Foam::umpireMemoryPool::copyOut<T>    (T* poolPtr, T* ptr, uint64 nElements, uint64 offset);              \
template void   Foam::umpireMemoryPool::memSet<T>     (T* poolPtr, const T& value, uint64 nElements, uint64 offset);      \
template void   Foam::umpireMemoryPool::memCopy<T>    (T* tgtPtr,const T* srcPtr, uint64 nElements, uint64 tgtOffset, uint64 srcOffset); \
template T*     Foam::umpireMemoryPool::allocate<T>   (uint64 size, const T* ptr);                                        \
template void   Foam::umpireMemoryPool::free<T>       (T* ptr);

makeUmpireMemoryPoolFunctions(char)
makeUmpireMemoryPoolFunctions(Foam::label)
makeUmpireMemoryPoolFunctions(Foam::scalar)
makeUmpireMemoryPoolFunctions(Foam::vector)
makeUmpireMemoryPoolFunctions(Foam::tensor)


// ************************************************************************* //


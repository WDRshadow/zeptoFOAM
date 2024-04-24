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
    umpireMemoryPool

Description
    A naive implementation of a memory pool with a fixed size

SourceFiles
    MemoryPool.H
    umpireMemoryPool.H
    umpireMemoryPool.C
\* ---------------------------------------------------------------------------*/


#ifndef umpire_Memory_Pool_Executor_H
#define umpire_Memory_Pool_Executor_H

#include <iostream>
#include "MemoryPool.H"
#include "memoryPoolExecutor.H"
#include <umpire/ResourceManager.hpp>
#include <umpire/Allocator.hpp>
#include <umpire/strategy/DynamicPoolList.hpp>
#include <umpire/strategy/mixins/Inspector.hpp>

namespace Foam
{

class umpireMemoryPool:
    public MemoryPool
{

private:

    // umpire resource manager
    umpire::ResourceManager& rm_;

    // umpire allocator
    umpire::Allocator allocator_;

    // tmp umpire allocator to use for copy and memset ops
    umpire::Allocator tmpAllocator_;

    // umpire strategy to register/deregister allocation
    umpire::strategy::DynamicPoolList* st_;
    umpire::strategy::mixins::Inspector inspector_;

    // Unique instance of this class
    static umpireMemoryPool* instance;

    // Private constructor to prevent instancing
    umpireMemoryPool(uint64 estimatedNumBytes);

public:

    // Class destructor
    virtual ~umpireMemoryPool();

    // new function
    template<typename T>
    T* allocate(uint64 size, const T* ptr = nullptr);
    
    void* allocate(uint64 size, void* ptr = nullptr);

    // free function
    template<typename T = char>
    void free(T* ptr);
    
    void free(void* ptr);

    // Returns size of array (in bytes if type not specified)
    template<typename T = char>
    uint64 arraySizeInBytes(T* poolPtr);
    
    uint64 arraySizeInBytes(void* poolPtr);

    // Copies data in pool
    template<typename T>
    void copyIn(T* poolPtr, const T* const ptr, uint64 nElements = 0, uint64 offset = 0);
    
    void copyIn(void* poolPtr, void* ptr, uint64 nElementsInBytes = 0, uint64 offsetInBytes = 0);

    // Copies data from pool
    template<typename T>
    void copyOut(T* poolPtr, T* ptr, uint64 nElements = 0, uint64 offset = 0);
    
    void copyOut(void* poolPtr, void* ptr, uint64 nElementsInBytes = 0, uint64 offsetInBytes = 0);

    // Set the memory to a value for each byte of specified memory
    template<typename T>
    void memSet(T* poolPtr, const T& value, uint64 nElements = 0, uint64 offset = 0);

    void memSet(void* poolPtr, const void* value, size_t sizeOfValue, uint64 nElementsInBytes = 0, uint64 offsetInBytes = 0);

    // Copy from one block of the memory pool to another
    template<typename T>
    void memCopy(T* tgtPtr,const T* srcPtr, uint64 nElements = 0,  uint64 tgtOffset = 0, uint64 srcOffset = 0);

    void memCopy
    (
        void* tgtPtr,
        void* srcPtr,
        uint64 nElementsInBytes = 0,
        uint64 tgtOffsetInBytes = 0,
        uint64 srcOffsetInBytes = 0
    );

    // Returns pool size
    uint64 size() const
    {
        return allocator_.getActualSize();
    };

    // Returns allocated size
    uint64 allocatedSize() const
    {
        return allocator_.getCurrentSize();
    };

    // Returns allocated size
    uint64 unallocatedSize() const 
    {
        return this->size() - this->allocatedSize();
    };

    // Returns occupancy rate (percent)
    scalar occupancy()
    {
        scalar occupancy = 100 * scalar(this->allocatedSize()) / scalar(this->size());
        return occupancy;
    };

    void showAllocated(bool relative = false)
    {
        NotImplemented;
    };

    void showUnallocated(bool relative = false)
    {
        NotImplemented;
    };

    /* Static access method (first call). */
    static umpireMemoryPool* getInstance(uint64 estimatedNumBytes);
    
    /* Static access method. */
    static umpireMemoryPool* getInstance();
};


// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

} // End namespace Foam

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

#endif

// ************************************************************************* //


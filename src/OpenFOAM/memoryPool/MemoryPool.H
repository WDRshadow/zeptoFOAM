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
    MemoryPool

Description
    A naive implementation of a memory pool

SourceFiles
    MemoryPool.H

\*---------------------------------------------------------------------------*/

#ifndef Memory_Pool_H
#define Memory_Pool_H

#include "label.H"
#include "word.H"
#include "scalar.H"
#include "vector.H"
#include "tensor.H"
#include "error.H"
#include <map>
#include "dataTypes.H"

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

#ifdef FULLDEBUG
#define memPoolDebug( ... ) \
    printf( __VA_ARGS__ );
#else
#define memPoolDebug( ... )
#endif

namespace Foam
{

/*---------------------------------------------------------------------------*\
                           Class MemoryPool Declaration
\*---------------------------------------------------------------------------*/

class MemoryPool
{
private:
    // Unique instance of this class
    static MemoryPool* instance;

protected:

    uint64 size_;
    uint64 allocatedSize_;
    uint64 unallocatedSize_;
    uint64 maxOccupancy_;

public:

    // Constructor
    MemoryPool(uint64 estimatedSize = 134217728):
        size_(0),
        allocatedSize_(0),
        unallocatedSize_(0),
        maxOccupancy_(0)
    {};

    // Destructor
    virtual ~MemoryPool() {};
    
    // new function
    //template<typename T>
    //T* allocate(uint64 size, const T* ptr = nullptr);
    
    virtual void* allocate(uint64 size, void* ptr = nullptr) = 0;

    // free function
    //template<typename T = char>
    //void free(T* ptr);
    
    virtual void free(void* ptr) = 0;

    // Returns size of array (in bytes if type not specified)
    //template<typename T = char>
    //uint64 arraySizeInBytes(T* poolPtr);
    
    virtual uint64 arraySizeInBytes(void* poolPtr) = 0;

    // Copies data in pool
    //template<typename T>
    //void copyIn(T* poolPtr, const T* const ptr, uint64 nElements = 0, uint64 offset = 0);
    
    virtual void copyIn(void* poolPtr, void* ptr, uint64 nElementsInBytes = 0, uint64 offsetInBytes = 0) = 0;

    // Copies data from pool
    // template<typename T>
    //void copyOut(T* poolPtr, T* ptr, uint64 nElements = 0, uint64 offset = 0);
    
    virtual void copyOut(void* poolPtr, void* ptr, uint64 nElementsInBytes = 0, uint64 offsetInBytes = 0) = 0;

    // Set the memory to a value for each byte of specified memory
    //template<typename T>
    //void memSet(T* poolPtr, const T& value, uint64 nElements = 0, uint64 offset = 0);
    
    virtual void memSet
    (
        void* poolPtr,
        const void* value,
        size_t sizeOfValue,
        uint64 nElementsInBytes = 0,
        uint64 offsetInBytes = 0
    ) = 0;

    // Copy from one block of the memory pool to another
    //template<typename T>
    //void memCopy(T* tgtPtr, const T* srcPtr, uint64 nElements = 0, uint64 tgtOffset = 0, uint64 srcOffset = 0);
    
    virtual void memCopy
    (
        void* tgtPtr,
        void* srcPtr,
        uint64 nElementsInBytes = 0,
        uint64 tgtOffsetInBytes = 0,
        uint64 srcOffsetInBytes = 0
    ) = 0;
    
    // Returns pool size
    virtual uint64 size() const = 0;

    // Returns allocated size
    virtual uint64 allocatedSize() const = 0;

    // Returns allocated size
    virtual uint64 unallocatedSize() const = 0;

    // Returns occupancy rate (percent)
    virtual scalar occupancy() const 
    {
        return 100 * scalar(this->allocatedSize()) / scalar(this->size());
    };

    // Returns max occupancy reached
    virtual uint64 maxOccupancy() const
    {
        return maxOccupancy_;
    };

    // Prints list of allocated blocks
    virtual void showAllocated(bool relative = false) = 0;

    // Prints list of unallocated blocks
    virtual void showUnallocated(bool relative = false) = 0;

    /* Static access method (first call). */
    static MemoryPool* getInstance(uint64 estimatedNumBytes);

    /* Static access method. */
    static MemoryPool* getInstance();

};

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

} // End namespace Foam

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

#endif

// ************************************************************************* //

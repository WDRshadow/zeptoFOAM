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

protected:

    char* v_;
    uint64 size_;
    uint64 allocatedSize_;
    uint64 unallocatedSize_;
    uint64 maxOccupancy_;

    typedef std::map<char*, uint64> blockList;
    typedef std::pair<char*, uint64> blockPair;

    blockList unusedBlockList_;
    blockList usedBlockList_;

public:

    // Constructor
    MemoryPool(uint64 estimatedSize = 134217728):
        v_(nullptr),
        size_(0),
        allocatedSize_(0),
        unallocatedSize_(0),
        maxOccupancy_(0)
    {};

    // Destructor
    virtual ~MemoryPool() {};

    // new function
    template<typename T>
    T* allocate(uint64 size, const T* ptr = nullptr);

    // free function
    template<typename T = char>
    void free(T* ptr);

    // Returns size of array (in bytes if type not specified)
    template<typename T = char>
    uint64 arraySize(T* poolPtr);

    // Copies data in pool
    template<typename T>
    void copyIn(T* poolPtr, T* ptr, uint64 nElements = 0, uint64 offset = 0);

    // Copies data from pool
    template<typename T>
    void copyOut(T* poolPtr, T* ptr, uint64 nElements = 0, uint64 offset = 0);

    // Set the memory to a value for each byte of specified memory
    template<typename T>
    void memSet(T* poolPtr, const T& value, uint64 nElements = 0, uint64 offset = 0);

    // Copy from one block of the memory pool to another
    template<typename T>
    void memCopy(T* tgtPtr, T* srcPtr, uint64 nElements = 0, uint64 srcOffset = 0, uint64 srcOffset = 0);

    // Returns pool size
    virtual uint64 size() const
    {
        return size_;
    };

    // Returns allocated size
    virtual uint64 allocatedSize()
    {
        return allocatedSize_;
    };

    // Returns allocated size
    virtual uint64 unallocatedSize()
    {
        return unallocatedSize_;
    };

    // Returns occupancy rate (percent)
    virtual scalar occupancy()
    {
        return 100 * scalar(this->allocatedSize()) / scalar(this->size());
    };

    // Returns max occupancy reached
    virtual uint64 maxOccupancy()
    {
        return maxOccupancy_;
    };

    // Prints list of allocated blocks
    virtual void showAllocated(bool relative = false)
    {
        uint64 offset = 0;
        if (relative)
            offset = reinterpret_cast<uint64>(this->v_);
        for ( blockList::iterator ii = this->usedBlockList_.begin(); ii != this->usedBlockList_.end(); ii++ )
            printf("At address: %15llu,   allocated block of size %15llu bytes.\n", reinterpret_cast<uint64>(ii->first) - offset, ii->second);
        return;
    };

    // Prints list of unallocated blocks
    virtual void showUnallocated(bool relative = false)
    {
        uint64 offset = 0;
        if (relative)
            offset = reinterpret_cast<uint64>(this->v_);
        for ( blockList::iterator ii = this->unusedBlockList_.begin(); ii != this->unusedBlockList_.end(); ii++ )
            printf("At address: %15llu, unallocated block of size %15llu bytes.\n", reinterpret_cast<uint64>(ii->first) - offset, ii->second);

        return;
    };

};

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

} // End namespace Foam

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

#endif

// ************************************************************************* //

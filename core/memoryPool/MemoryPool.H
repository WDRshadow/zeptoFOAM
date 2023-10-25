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
#include "error.H"
#include <map>
#include "dataTypes.H"

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

namespace Foam
{

/*---------------------------------------------------------------------------*\
                           Class MemoryPool Declaration
\*---------------------------------------------------------------------------*/

class MemoryPool
{

protected:

    char* v_;
    char* tip_;
    uint64 size_;
    uint64 allocatedSize_;
    std::map<word, poolArray> memMap_;

    typedef std::map<char*, uint64> blockList;
    typedef std::pair<char*, uint64> blockPair;

    blockList unusedBlockList_;
    blockList usedBlockList_;

public:

    // Constructor
    MemoryPool(uint64 estimatedSize = 134217728):
        v_(nullptr),
        tip_(nullptr),
        size_(0),
        allocatedSize_(0)
    {};

    // new function
    template<typename T>
    T* allocate(uint64 size, T* ptr = nullptr);

    // free function
    template<typename T = char>
    void free(T* ptr);

    // Push function
    template<typename T>
    T* push(word name, uint64 size, T* ptr = nullptr);

    // Create alias at position originPtr in the memory pool
    template<typename T>
    T* createAlias(word name, uint64 size, T* originPtr, T* ptr = nullptr);

    // Create alias  at position ptr(originName)+offset
    template<typename T>
    T* createAlias(word name, uint64 size, word originName, uint64 offset = 0, T* ptr = nullptr);

    // Pop function
    void pop(word name);

    // Returns size of array (in bytes if type not specified)
    template<typename T = char>
    uint64 arraySize(word name);

    // Returns pointer to array
    template<typename T>
    T* ptr(word name);

    // Copies data in pool
    template<typename T>
    void copyIn(word name, T* ptr, uint64 nElements = 0, uint64 offset = 0);

    // Copies data from pool
    template<typename T>
    void copyOut(word name, T* ptr, uint64 nElements = 0, uint64 offset = 0);

    // Set the memory to a value for each byte of specified memory
    template<typename T>
    void memSet(word name, T& value, uint64 nElements = 0, uint64 offset = 0);

    // Copies data in pool
    template<typename T>
    void copyIn(T* poolPtr, T* ptr, uint64 nElements = 0, uint64 offset = 0);

    // Copies data from pool
    template<typename T>
    void copyOut(T* poolPtr, T* ptr, uint64 nElements = 0, uint64 offset = 0);

    // Set the memory to a value for each byte of specified memory
    template<typename T>
    void memSet(T* poolPtr, T& value, uint64 nElements = 0, uint64 offset = 0);

    // Returns pool size
    uint64 size() const
    {
        return size_;
    };

    // Returns allocated size
    uint64 allocatedSize()
    {
        uint64 unallocatedSize = 0;
        for ( blockList::iterator ii = this->unusedBlockList_.begin(); ii != this->unusedBlockList_.end(); ii++ )
            unallocatedSize += ii->second;
        return size_ - unallocatedSize;
    };

    // Returns occupancy rate (percent)
    scalar occupancy()
    {
        return 100 * scalar(this->allocatedSize()) / scalar(size_);
    };

    // Prints list of allocated blocks
    void showAllocated(bool relative = false)
    {
        uint64 offset = 0;
        if (relative)
            offset = (uint64) this->v_;
        for ( blockList::iterator ii = this->usedBlockList_.begin(); ii != this->usedBlockList_.end(); ii++ )
            printf("At address: %15llu,   allocated block of size %15llu bytes.\n", (uint64) ii->first - offset, ii->second);
        return;
    };

    // Prints list of unallocated blocks
    void showUnallocated(bool relative = false)
    {
        uint64 offset = 0;
        if (relative)
            offset = (uint64) this->v_;
        for ( blockList::iterator ii = this->unusedBlockList_.begin(); ii != this->unusedBlockList_.end(); ii++ )
            printf("At address: %15llu, unallocated block of size %15llu bytes.\n", (uint64) ii->first - offset, ii->second);

        return;
    };

};

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

} // End namespace Foam

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

#endif

// ************************************************************************* //

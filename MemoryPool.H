/*---------------------------------------------------------------------------*\
  =========                 |
  \\      /  F ield         | OpenFOAM: The Open Source CFD Toolbox
   \\    /   O peration     |
    \\  /    A nd           | www.openfoam.com
     \\/     M anipulation  |
-------------------------------------------------------------------------------
    Copyright (C) 2011-2016 OpenFOAM Foundation
    Copyright (C) 2017-2022 OpenCFD Ltd.
    Copyright (C) 2022      CINECA.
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
#include "error.H"
#include <map>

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
    label size_;
    label allocatedSize_;
    std::map<word, label> memMap_;

public:

    // Constructor
    MemoryPool(label estimatedSize = 1024):
        v_(nullptr),
        tip_(nullptr),
        size_(0),
        allocatedSize_(0)
    {};

    // Push function
    template<typename T>
    T* push(word name, label size)
    {
        label sizeInBytes = sizeof(T)*size;
        this->allocatedSize_ += sizeInBytes;
        if (this->allocatedSize_ > this->size_)
        {
            Info << "ERROR: not enough memory in pool!" << nl;
            this->allocatedSize_ -= sizeInBytes;
            return nullptr;
        }
        T* tmp = (T*) this->tip_;
        this->memMap_.insert(std::pair<word, label>(name, sizeInBytes));
        this->tip_ += sizeInBytes;
        return tmp;
    };

    // Pop function
    void pop(word name);

    // Returns pointer to array
    template<typename T>
    T* ptr(word name)
    {
        std::map<word, label>::iterator ii     = this->memMap_.begin();
        std::map<word, label>::iterator ii_end = this->memMap_.find(name);
        if (ii_end == this->memMap_.end())
        {
            Info << "ERROR: key " << name << " not found!" << nl;
            return nullptr;
        }
        label totByteOffset = 0;
        for ( ; ii != ii_end; ii++) totByteOffset += ii->second;
        return (T*) (this->v_ + totByteOffset);
    };

    // Returns pool size
    label size() const
    {
        return size_;
    };

    // Returns allocated size
    label allocatedSize() const
    {
        return allocatedSize_;
    };

    // Returns occupancy rate
    scalar occupancy() const
    {
        return 100 * scalar(allocatedSize_) / scalar(size_);
    };

};



// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

} // End namespace Foam

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

#endif

// ************************************************************************* //


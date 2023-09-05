/*---------------------------------------------------------------------------*\
  =========                 |
  \\      /  F ield         | OpenFOAM: The Open Source CFD Toolbox
   \\    /   O peration     |
    \\  /    A nd           | www.openfoam.com
     \\/     M anipulation  |
-------------------------------------------------------------------------------
    Copyright (C) 2011-2016 OpenFOAM Foundation
    Copyright (C) 2017-2022 OpenCFD Ltd.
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

#include "MemoryPool.H"
#include "CPUMemoryPool.H"
#include "error.H"

// * * * * * * * * * * * * * * * Constructors  * * * * * * * * * * * * * * * //


// Constructor
Foam::CPUMemoryPool::CPUMemoryPool(label estimatedNumBytes)
{
    this->v_ = nullptr;
    this->size_ = 0;
    this->allocatedSize_ = 0;
    this->tip_ = nullptr;
    if (estimatedNumBytes > 0)
    {
        // Allocates memory pool
        this->v_ = new char[estimatedNumBytes];
        this->size_ = estimatedNumBytes;
        this->tip_ = this->v_;
    }
};

// * * * * * * * * * * * * * Public Member Functions  * * * * * * * * * * * //

// Push function
//template <typename T>
// char* Foam::MemoryPool::push(word name, label size)
// {
//     label sizeInBytes = size; //sizeof(T)*size;
//     this->allocatedSize_ += sizeInBytes;
//     if (this->allocatedSize_ > this->size_)
//     {
//     	Info << "ERROR: not enough memory in pool!" << nl;
//         this->allocatedSize_ -= sizeInBytes;
// 	    return nullptr;
//     }
//     //T* tmp = reinterpret_cast<T*>(this->tip_);
//     char* tmp = this->tip_;
//     this->memMap_.insert(std::pair<word, label>(name, sizeInBytes));
//     this->tip_ += sizeInBytes;
//     return tmp;
// };

// Pop function
void Foam::CPUMemoryPool::pop(word name)
{
    std::map<word, label>::iterator last = --this->memMap_.end();

    if (name == last->first)
    {
        this->tip_ -= last->second;
	    this->allocatedSize_ -= last->second;
        this->memMap_.erase(name);
    }
    else
    {
        Info << "WARNING: " << name << " is not the last element." << nl;
    }

    return;
};

// * * * * * * * * * * * * * Private Member Functions  * * * * * * * * * * * //

// ************************************************************************* //

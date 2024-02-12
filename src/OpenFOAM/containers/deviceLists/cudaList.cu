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


// ************************************************************************* //

#include "cudaList.H"
#include "error.H"

// * * * * * * * * * * * * * Public Member Functions  * * * * * * * * * * * //

// Copies data into pool from OpenFOAM UList
template<class T>
void Foam::cudaList<T>::copyIn(const UList<T>& srcList, uint64 nElements, uint64 offset)
{
    cudaMemoryPool::getInstance()->template copyIn<T>(this->v_, srcList.cdata(), nElements, offset);
    return;
}

// Copies data into pool from array
template<class T>
void Foam::cudaList<T>::copyIn(const T* const srcData, uint64 nElements, uint64 offset)
{
    cudaMemoryPool::getInstance()->template copyIn<T>(this->v_, srcData, nElements, offset);
    return;
}

// Copies data from pool into OpenFOAM UList
template<class T>
void Foam::cudaList<T>::copyOut(UList<T>& tgtList, uint64 nElements, uint64 offset) const
{
    cudaMemoryPool::getInstance()->template copyOut<T>(this->v_, tgtList.data(), nElements, offset);
    return;
}

// Copies data from pool into tgtData
template<class T>
void Foam::cudaList<T>::copyOut(const T* tgtData, uint64 nElements, uint64 offset) const
{
    cudaMemoryPool::getInstance()->template copyOut<T>(this->v_, tgtData, nElements, offset);
    return;
}

// Set the memory to a value for each byte of specified memory
template<class T>
void Foam::cudaList<T>::memSet(T& value, uint64 nElements, uint64 offset)
{
    cudaMemoryPool::getInstance()->template memSet<T>(this->v_, value, nElements, offset);
    return;
}


// * * * * * * * * * * * * * * * Constructors  * * * * * * * * * * * * * * * //

//- Default constructor
template<class T>
Foam::cudaList<T>::cudaList():
    Foam::deviceList<T>::deviceList()
{
    this->v_ = nullptr;
    memPoolDebug("\tAllocating empty list %llu\n", reinterpret_cast<uint64>(this));
}

//- Construct with given size initializing from array
template<class T>
Foam::cudaList<T>::cudaList(const label size, T* srcData):
    Foam::deviceList<T>::deviceList(size, srcData)
{
    if (size < 0)
    {
        FatalErrorInFunction
            << "bad size " << size
            << abort(FatalError);
    }
    this->v_ = cudaMemoryPool::getInstance()->template allocate<T>(this->size_, this->srcData_);
    memPoolDebug("\tAllocating list %llu at block %llu\n", reinterpret_cast<uint64>(this), reinterpret_cast<uint64>(this->v_));
}

//- Construct with given size initializing all elements to constant value
template<class T>
Foam::cudaList<T>::cudaList(const label size, T value):
    Foam::deviceList<T>::deviceList(size)
{
    if (this->size_ < 0)
    {
        FatalErrorInFunction
            << "bad size " << size
            << abort(FatalError);
    }
    this->v_ = cudaMemoryPool::getInstance()->template allocate<T>(this->size_, this->srcData_);
    memPoolDebug("\tAllocating list %llu at block %llu\n", reinterpret_cast<uint64>(this), reinterpret_cast<uint64>(this->v_));
    cudaMemoryPool::getInstance()->template memSet<T>(this->v_, value);
}

//- Copy constructor
template<class T>
Foam::cudaList<T>::cudaList(const cudaList<T>& list):
    Foam::deviceList<T>::deviceList(list.size(), const_cast<T*>(list.srcData()))
{
    if (this->size_ < 0)
    {
        FatalErrorInFunction
            << "bad size " << this->size_
            << abort(FatalError);
    }
    this->v_ = cudaMemoryPool::getInstance()->template allocate<T>(this->size_, this->srcData_);
    memPoolDebug("\tAllocating list %llu at block %llu\n", reinterpret_cast<uint64>(this), reinterpret_cast<uint64>(this->v_));
    cudaMemoryPool::getInstance()->template memCopy<T>(this->v_, const_cast<T*>(list.cdata()));
}

//- Copy constructor
template<class T>
Foam::cudaList<T>::cudaList(cudaList<T>& list, bool reuse):
    Foam::deviceList<T>::deviceList(list.size(), const_cast<T*>(list.srcData()))
{
    if (reuse)
    {
        // Steal content
        this->v_ = list.v_;
        list.v_ = nullptr;
        list.size_ = 0;
        return;
    }

    if (this->size_ < 0)
    {
        FatalErrorInFunction
            << "bad size " << this->size_
            << abort(FatalError);
    }
    this->v_ = cudaMemoryPool::getInstance()->template allocate<T>(this->size_, this->srcData_);
    memPoolDebug("\tAllocating list %llu at block %llu\n", reinterpret_cast<uint64>(this), reinterpret_cast<uint64>(this->v_));
    cudaMemoryPool::getInstance()->template memCopy<T>(this->v_, const_cast<T*>(list.cdata()));
}

//- Destructor
template<class T>
Foam::cudaList<T>::~cudaList()
{
    if (this->v_)
    {
        cudaMemoryPool::getInstance()->template free<T>(this->v_);
        memPoolDebug("\tDeallocating list %llu at block %llu\n", reinterpret_cast<uint64>(this), reinterpret_cast<uint64>(this->v_));
    }
    else
    {
        memPoolDebug("\tDeallocating empty list %llu\n", reinterpret_cast<uint64>(this));
    }
    this->clear();
}


// * * * * * * * * * * * * * * STL Member Functions  * * * * * * * * * * * * //

// * * * * * * * * * * * * * * * Member Operators  * * * * * * * * * * * * * //

//- Copies data from one list to another already initialized
template<class T>
void Foam::cudaList<T>::operator=(const cudaList<T>& list)
{
    if (this == &list)
    {
        return;  // Self-assignment is a no-op
    }

    // Only assign field contents not ID
    cudaMemoryPool::getInstance()->template memCopy<T>(this->v_, const_cast<T*>(list.cdata()));
}

//- Copies a constant value to the whole list
template<class T>
void Foam::cudaList<T>::operator=(const T& value)
{
    cudaMemoryPool::getInstance()->template memSet<T>(this->v_, value);
}

// * * * * * * * * * * * *  Explicit Instantation  * * * * * * * * * * * * * //

template class Foam::cudaList<Foam::label>;
template class Foam::cudaList<Foam::scalar>;
template class Foam::cudaList<Foam::vector>;
template class Foam::cudaList<Foam::tensor>;

// ************************************************************************* //


// ************************************************************************* //

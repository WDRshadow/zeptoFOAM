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

#include "cudaList.H"
#include "error.H"

// * * * * * * * * * * * * * Public Member Functions  * * * * * * * * * * * //

// Copies data in pool from previously set srcData_
template<class T>
void Foam::cudaList<T>::copyIn(uint64 nElements, uint64 offset)
{
    cudaMemoryPool::getInstance()->template copyIn<T>(this->listName_, this->srcData_, nElements, offset);
    return;
}

// Copies data in pool from srcData
template<class T>
void Foam::cudaList<T>::copyIn(T* srcData, uint64 nElements, uint64 offset)
{
    cudaMemoryPool::getInstance()->template copyIn<T>(this->listName_, srcData, nElements, offset);
    return;
}

// Copies data from pool into previously set srcData_
template<class T>
void Foam::cudaList<T>::copyOut(uint64 nElements, uint64 offset)
{
    cudaMemoryPool::getInstance()->template copyOut<T>(this->listName_, this->srcData_, nElements, offset);
    return;
}

// Copies data from pool into tgtData
template<class T>
void Foam::cudaList<T>::copyOut(T* tgtData, uint64 nElements, uint64 offset)
{
    cudaMemoryPool::getInstance()->template copyOut<T>(this->listName_, tgtData, nElements, offset);
    return;
}

// Set the memory to a value for each byte of specified memory
template<class T>
void Foam::cudaList<T>::memSet(T& value, uint64 nElements, uint64 offset)
{
    cudaMemoryPool::getInstance()->template memSet<T>(this->listName_, value, nElements, offset);
    return;
}


// * * * * * * * * * * * * * * * Constructors  * * * * * * * * * * * * * * * //


template<class T>
Foam::cudaList<T>::cudaList():
    Foam::deviceList<T>::deviceList()
{}

//- Construct with given size initializing from array
template<class T>
Foam::cudaList<T>::cudaList(const word& listName, const label size, T* srcData):
    Foam::deviceList<T>::deviceList(listName, size, srcData)
{
    if (size < 0)
    {
        FatalErrorInFunction
            << "bad size " << size
            << abort(FatalError);
    }

    Info << "Allocating on GPU" << nl;

    this->v_ = cudaMemoryPool::getInstance()->template push<T>(this->listName_, this->size_, this->srcData_);
}

//- Construct with given size initializing all elements to constant value
template<class T>
Foam::cudaList<T>::cudaList(const word& listName, const label size, T value):
    Foam::deviceList<T>::deviceList(listName, size)
{
    if (this->size_ < 0)
    {
        FatalErrorInFunction
            << "bad size " << size
            << abort(FatalError);
    }

    Info << "Allocating on GPU" << nl;

    this->v_ = cudaMemoryPool::getInstance()->template push<T>(this->listName_, this->size_, this->srcData_);
    cudaMemoryPool::getInstance()->template memSet<T>(this->listName_, value);
}

//- Destructor
template<class T>
Foam::cudaList<T>::~cudaList()
{
    Info << "~cudaList::Destructor" << nl;
    this->clear();
}


// * * * * * * * * * * * * * * STL Member Functions  * * * * * * * * * * * * //

// * * * * * * * * * * * *  Explicit Instantation  * * * * * * * * * * * * * //
template class Foam::cudaList<Foam::scalar>;
template class Foam::cudaList<Foam::label>;
template class Foam::cudaList<Foam::vector>;

// ************************************************************************* //
#endif

// ************************************************************************* //
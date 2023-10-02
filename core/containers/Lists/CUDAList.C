/*---------------------------------------------------------------------------*\
  =========                 |
  \\      /  F ield         | OpenFOAM: The Open Source CFD Toolbox
   \\    /   O peration     |
    \\  /    A nd           | www.openfoam.com
     \\/     M anipulation  |
-------------------------------------------------------------------------------
    Copyright (C) 2011-2016 OpenFOAM Foundation
    Copyright (C) 2017-2022 OpenCFD Ltd.
    Copyright (C) 2022-2023 CINECA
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

#ifdef HAVE_CUDA
// ************************************************************************* //

#include "CUDAList.H"
#include "error.H"

// * * * * * * * * * * * * * Public Member Functions  * * * * * * * * * * * //

template<class T>
void Foam::CUDAList<T>::clear()
{
    if (this->size_ <= 0)
    {
        return;
    }
    // It is not possible to remove an element from the memory pool unless it is the last
    this->srcData_ = nullptr;
    this->v_ = nullptr;
    this->size_ = 0;
}

// * * * * * * * * * * * * * * * Constructors  * * * * * * * * * * * * * * * //


template<class T>
Foam::CUDAList<T>::CUDAList(CUDAMemoryPool& pool):
    Foam::deviceList<T>::deviceList(),
    pool_(pool)
{}

//- Construct with given size initializing from array
template<class T>
Foam::CUDAList<T>::CUDAList(CUDAMemoryPool& pool, const label len, T* srcData):
    Foam::deviceList<T>::deviceList(len, srcData),
    pool_(pool)
{
    if (len < 0)
    {
        FatalErrorInFunction
            << "bad size " << len
            << abort(FatalError);
    }

    Info << "Allocating on CPU" << nl;

    this->v_ = pool_.template push<T>(this->listName_, this->size_, this->srcData_);

}

//- Construct with given size initializing all elements to constant value
template<class T>
Foam::CUDAList<T>::CUDAList(CUDAMemoryPool& pool, const label len, T value):
    Foam::deviceList<T>::deviceList(len, srcData),
    pool_(pool)
{
    if (len < 0)
    {
        FatalErrorInFunction
            << "bad size " << len
            << abort(FatalError);
    }

    Info << "Allocating on CPU" << nl;

    this->v_ = pool_.template push<T>(this->listName_, this->size_, this->srcData_);
    // WIP: add data initialization
}


template<class T>
Foam::CUDAList<T>::~CUDAList()
{
    Info << "~CUDAList::Destructor" << nl;
    this->clear();
}


// * * * * * * * * * * * * * * STL Member Functions  * * * * * * * * * * * * //

// template<class T>
// inline typename Foam::CUDAList<T>::iterator
// Foam::CUDAList<T>::begin() noexcept
// {
//     return v_;
// }


// * * * * * * * * * * * *  Explicit Instantation  * * * * * * * * * * * * * //
template class Foam::CUDAList<Foam::scalar>;
template class Foam::CUDAList<Foam::label>;
template class Foam::CUDAList<Foam::vector>;

#endif

// ************************************************************************* //
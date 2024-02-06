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

#include "deviceList.H"
#include "error.H"
// #ifdef have_cuda
// #include <openacc.h>
// #endif

// * * * * * * * * * * * * * Public Member Functions  * * * * * * * * * * * //

template<class T>
void Foam::deviceList<T>::clear()
{
    if (this->size_ <= 0)
    {
        return;
    }
    this->size_     = 0;
    this->v_        = nullptr;
}

template<class T>
std::streamsize Foam::deviceList<T>::byteSize() const
{
    if (!is_contiguous<T>::value)
    {
        FatalErrorInFunction
            << "Invalid for non-contiguous data types"
            << abort(FatalError);
    }
    return this->size_bytes();
}
// * * * * * * * * * * * * * * * Constructors  * * * * * * * * * * * * * * * //

//- Construct with size and data source
template<class T>
Foam::deviceList<T>::deviceList(const label size):
    size_(size),
    v_(nullptr)
{
    if (this->size_ < 0)
    {
        FatalErrorInFunction
            << "bad size " << this->size_
            << abort(FatalError);
    }
}

template<class T>
Foam::deviceList<T>::~deviceList()
{
    this->clear();
}


// * * * * * * * * * * * * * * STL Member Functions  * * * * * * * * * * * * //

template<class T>
inline typename Foam::deviceList<T>::iterator
Foam::deviceList<T>::begin() noexcept
{
    return this->v_;
}

//template<class T>
//inline T& Foam::deviceList<T>::back()
//{
//    return this->operator[](this->size()-1);
//}
//
//
//template<class T>
//inline const T& Foam::deviceList<T>::back() const
//{
//    return this->operator[](this->size()-1);
//}
//
template<class T>
inline std::streamsize Foam::deviceList<T>::size_bytes() const noexcept
{
    return std::streamsize(size_)*sizeof(T);
}
// * * * * * * * * * * * *  Explicit Instantation  * * * * * * * * * * * * * //
template class Foam::deviceList<Foam::label>;
template class Foam::deviceList<Foam::scalar>;
template class Foam::deviceList<Foam::vector>;
template class Foam::deviceList<Foam::tensor>;
template class Foam::deviceList<char>;

// ************************************************************************* //

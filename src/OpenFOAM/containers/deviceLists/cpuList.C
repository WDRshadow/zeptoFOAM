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

#include "cpuList.H"
#include "error.H"

// * * * * * * * * * * * * * Public Member Functions  * * * * * * * * * * * //

// Copies data into pool from OpenFOAM UList
template<class T>
void Foam::cpuList<T>::copy(const cpuList<T>& srcList, uint64 tgtOffset, uint64 srcOffset)
{
    if (this->v_)
        cpuMemoryPool::getInstance()->template memCopy<T>(this->v_, srcList.cdata(), srcList.size(), tgtOffset, srcOffset);
    return;
}

// Copies data into pool from OpenFOAM UList
template<class T>
void Foam::cpuList<T>::copyIn(const UList<T>& srcList, uint64 nElements, uint64 offset)
{
    if (this->v_)
        cpuMemoryPool::getInstance()->template copyIn<T>(this->v_, srcList.cdata(), nElements, offset);
    return;
}

// Copies data into pool from array
template<class T>
void Foam::cpuList<T>::copyIn(const T* const srcData, uint64 nElements, uint64 offset)
{
    if (this->v_)
        cpuMemoryPool::getInstance()->template copyIn<T>(this->v_, srcData, nElements, offset);
    return;
}

// Copies data from pool into OpenFOAM UList
template<class T>
void Foam::cpuList<T>::copyOut(UList<T>& tgtList, uint64 nElements, uint64 offset) const
{
    if (this->v_)
        cpuMemoryPool::getInstance()->template copyOut<T>(this->v_, tgtList.data(), nElements, offset);
    return;
}

// Copies data from pool into tgtData
template<class T>
void Foam::cpuList<T>::copyOut(const T* tgtData, uint64 nElements, uint64 offset) const
{
    if (this->v_)
        cpuMemoryPool::getInstance()->template copyOut<T>(this->v_, tgtData, nElements, offset);
    return;
}

// Set the memory to a value for each byte of specified memory
template<class T>
void Foam::cpuList<T>::memSet(T& value, uint64 nElements, uint64 offset)
{
    if (this->v_)
        cpuMemoryPool::getInstance()->template memSet<T>(this->v_, value, nElements, offset);
    return;
}


template<class T>
void Foam::cpuList<T>::resize_nocopy(const label size)
{
    if (this->size_ != size)
    {
        if (this->v_)
        {
            cpuMemoryPool::getInstance()->template free<T>(this->v_);
        }
        this->clear();
        this->size_ = size;
        if (this->size_ < 0)
        {
            FatalErrorInFunction
                << "bad size " << size
                << abort(FatalError);
        }
        this->v_ = cpuMemoryPool::getInstance()->template allocate<T>(this->size_);
    }
}
// * * * * * * * * * * * * * * * Constructors  * * * * * * * * * * * * * * * //

//- Construct with given size initializing from array
template<class T>
Foam::cpuList<T>::cpuList(const label size, const T* srcData):
    Foam::deviceList<T>::deviceList(size)
{
    if (this->size_ < 0)
    {
        FatalErrorInFunction
            << "bad size " << size
            << abort(FatalError);
    }
    else if (this->size_ > 0)
    {
        this->v_ = cpuMemoryPool::getInstance()->template allocate<T>(this->size_, srcData);
        memPoolDebug("\tAllocating list %llu at block %llu\n", reinterpret_cast<uint64>(this), reinterpret_cast<uint64>(this->v_));
    }
    else if (this->size_ == 0)
        memPoolDebug("\tAllocating empty list %llu\n", reinterpret_cast<uint64>(this));
}

//- Construct with given size initializing all elements to constant value
template<class T>
Foam::cpuList<T>::cpuList(const label size, const T value):
    Foam::deviceList<T>::deviceList(size)
{
    if (size < 0)
    {
        FatalErrorInFunction
            << "bad size " << size
            << abort(FatalError);
    }
    else if (this->size_ > 0)
    {
        this->v_ = cpuMemoryPool::getInstance()->template allocate<T>(this->size_);
        memPoolDebug("\tAllocating list %llu at block %llu\n", reinterpret_cast<uint64>(this), reinterpret_cast<uint64>(this->v_));
        cpuMemoryPool::getInstance()->template memSet<T>(this->v_, value);
    }
    else if (this->size_ == 0)
        memPoolDebug("\tAllocating empty list %llu\n", reinterpret_cast<uint64>(this));
}

//- Copy constructor
template<class T>
Foam::cpuList<T>::cpuList(const cpuList<T>& list):
    Foam::deviceList<T>::deviceList(list.size())
{
    if (this->size_ < 0)
    {
        FatalErrorInFunction
            << "bad size " << this->size_
            << abort(FatalError);
    }
    else if (this->size_ > 0)
    {
        this->v_ = cpuMemoryPool::getInstance()->template allocate<T>(this->size_);
        memPoolDebug("\tAllocating list %llu at block %llu\n", reinterpret_cast<uint64>(this), reinterpret_cast<uint64>(this->v_));
        cpuMemoryPool::getInstance()->template memCopy<T>(this->v_, const_cast<T*>(list.cdata()));
    }
    else if (this->size_ == 0)
        memPoolDebug("\tAllocating empty list %llu\n", reinterpret_cast<uint64>(this));
}

//- Copy constructor, reuse
template<class T>
Foam::cpuList<T>::cpuList(cpuList<T>& list, bool reuse):
    Foam::deviceList<T>::deviceList(list.size())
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
    else if (this->size_ > 0)
    {
        this->v_ = cpuMemoryPool::getInstance()->template allocate<T>(this->size_);
        memPoolDebug("\tAllocating list %llu at block %llu\n", reinterpret_cast<uint64>(this), reinterpret_cast<uint64>(this->v_));
        cpuMemoryPool::getInstance()->template memCopy<T>(this->v_, const_cast<T*>(list.cdata()));
    }
    else if (this->size_ == 0)
        memPoolDebug("\tAllocating empty list %llu\n", reinterpret_cast<uint64>(this));
}

template<class T>
Foam::cpuList<T>::~cpuList()
{
    if (this->v_)
    {
        cpuMemoryPool::getInstance()->template free<T>(this->v_);
        memPoolDebug("\tDeallocating list %llu at block %llu\n", reinterpret_cast<uint64>(this), reinterpret_cast<uint64>(this->v_));
    }
    else
        memPoolDebug("\tDeallocating empty list %llu\n", reinterpret_cast<uint64>(this));
    this->clear();
}


template<class T>
Foam::Ostream& Foam::cpuList<T>::writeList
(
    Ostream& os,
    const label shortLen
) const
{
    const cpuList<T>& list = *this;
    const label len = list.size();

    if (os.format() == IOstreamOption::BINARY && is_contiguous<T>::value)
    {
        // Binary and contiguous

        os << nl << len << nl;

        if (len)
        {
            // write(...) includes surrounding start/end delimiters
            os.write(list.cdata_bytes(), list.size_bytes());
        }
    }
    //else if (len > 1 && is_contiguous<T>::value)
    //{
    //    // Two or more entries, and all entries have identical values.
    //    os  << len << token::BEGIN_BLOCK << list[0] << token::END_BLOCK;
    //}
    else if
    (
        (len <= 1 || !shortLen)
     ||
        (
            (len <= shortLen)
         &&
            (
                is_contiguous<T>::value
             || Detail::ListPolicy::no_linebreak<T>::value
            )
        )
    )
    {
        // Single-line output

        // Size and start delimiter
        os << len << token::BEGIN_LIST;

        // Contents
        for (label i=0; i < len; ++i)
        {
            if (i) os << token::SPACE;
            os << list[i];
        }

        // End delimiter
        os << token::END_LIST;
    }
    else
    {
        // Multi-line output

        // Size and start delimiter
        os << nl << len << nl << token::BEGIN_LIST << nl;

        // Contents
        for (label i=0; i < len; ++i)
        {
            os << list[i] << nl;
        }

        // End delimiter
        os << token::END_LIST << nl;
    }

    os.check(FUNCTION_NAME);
    return os;
}
// * * * * * * * * * * * * * * STL Member Functions  * * * * * * * * * * * * //

// * * * * * * * * * * * * * * * Member Operators  * * * * * * * * * * * * * //

//- Copies data from one list to another already initialized
template<class T>
void Foam::cpuList<T>::operator=(const cpuList<T>& list)
{
    if (this == &list)
    {
        return;  // Self-assignment is a no-op
    }

    // Only assign field contents not ID
    if (this->v_)
        cpuMemoryPool::getInstance()->template memCopy<T>(this->v_, const_cast<T*>(list.cdata()));

}

//- Copies a constant value to the whole list
template<class T>
void Foam::cpuList<T>::operator=(const T& value)
{
    if (this->v_)
        cpuMemoryPool::getInstance()->template memSet<T>(this->v_, value);
}

// * * * * * * * * * * * *  Explicit Instantation  * * * * * * * * * * * * * //
template class Foam::cpuList<Foam::label>;
template class Foam::cpuList<Foam::scalar>;
template class Foam::cpuList<Foam::vector>;
template class Foam::cpuList<Foam::tensor>;
template class Foam::cpuList<char>;

template Foam::Ostream& Foam::operator<<(Foam::Ostream& os, const Foam::cpuList<Foam::scalar>& list);
template Foam::Ostream& Foam::operator<<(Foam::Ostream& os, const Foam::cpuList<Foam::vector>& list);
template Foam::Ostream& Foam::operator<<(Foam::Ostream& os, const Foam::cpuList<Foam::tensor>& list);

// ************************************************************************* //

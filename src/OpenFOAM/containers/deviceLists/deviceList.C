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


// * * * * * * * * * * * * * * * Constructors  * * * * * * * * * * * * * * * //

//- Construct with given size initializing from array
template<class T>
Foam::deviceList<T>::deviceList(const label size, const T* srcData)
{
    if (size < 0)
    {
        FatalErrorInFunction
            << "bad size " << size
            << abort(FatalError);
    }
    else if (size > 0)
    {
        this->size_ = size;
        //this->v_ = memoryPool::getInstance()->template allocate<T>(size, srcData);
        this->v_ = reinterpret_cast<T*>(memoryPool::getInstance()->allocate(size*sizeof(T), (void*)srcData));

        memPoolDebug("\tAllocating list %llu at block %llu\n",
                     reinterpret_cast<uint64>(this), reinterpret_cast<uint64>(this->v_));
    }
    else
    {
        this->size_ = 0;
        this->v_ = nullptr;

        memPoolDebug("\tAllocating empty list %llu\n", reinterpret_cast<uint64>(this));
    }
}

//- Construct with given size initializing all elements to constant value
template<class T>
Foam::deviceList<T>::deviceList(const label size, const T value)
{
    if (size < 0)
    {
        FatalErrorInFunction
            << "bad size " << size
            << abort(FatalError);
    }
    else if (size > 0)
    {
        this->size_ = size;
        // this->v_ = memoryPool::getInstance()->template allocate<T>(size);
        this->v_ = reinterpret_cast<T*>(memoryPool::getInstance()->allocate(size*sizeof(T)));
        //memoryPool::getInstance()->template memSet<T>(this->v_, value);
        memoryPool::getInstance()->memSet
        (
            (void*)this->v_,
            (const void*)&value,
            sizeof(T)
        );

        memPoolDebug("\tAllocating list %llu at block %llu\n",
                     reinterpret_cast<uint64>(this), reinterpret_cast<uint64>(this->v_));
    }
    else
    {
        this->size_ = 0;
        this->v_ = nullptr;

        memPoolDebug("\tAllocating empty list %llu\n", reinterpret_cast<uint64>(this));
    }
}

//- Copy constructor
template<class T>
Foam::deviceList<T>::deviceList(const deviceList<T>& list)
{
    if (list.size() < 0)
    {
        FatalErrorInFunction
            << "bad size " << list.size()
            << abort(FatalError);
    }
    else if (list.size() > 0)
    {
        this->size_ = list.size();
        this->v_ = reinterpret_cast<T*>(memoryPool::getInstance()->allocate(list.size()*sizeof(T)));
        //this->v_ = memoryPool::getInstance()->template allocate<T>(list.size());
        //memoryPool::getInstance()->template memCopy<T>(this->v_, const_cast<T*>(list.cdata()));
        memoryPool::getInstance()->memCopy((void*)this->v_, (void*)list.cdata());

        memPoolDebug("\tAllocating list %llu at block %llu\n",
                     reinterpret_cast<uint64>(this), reinterpret_cast<uint64>(this->v_));

    }
    else
    {
        this->size_ = 0;
        this->v_ = nullptr;

        memPoolDebug("\tAllocating empty list %llu\n", reinterpret_cast<uint64>(this));
    }
}

//- Copy constructor, reuse
template<class T>
Foam::deviceList<T>::deviceList(deviceList<T>& list, bool reuse)
{
    if (reuse)
    {
        // Steal content
        this->size_ = list.size();
        this->v_ = list.v_;
        list.v_ = nullptr;
        list.size_ = 0;

        return;
    }

    if (list.size() < 0)
    {
        FatalErrorInFunction
            << "bad size " << list.size()
            << abort(FatalError);
    }
    else if (list.size() > 0)
    {
        this->size_ = list.size();
        this->v_ = reinterpret_cast<T*>(memoryPool::getInstance()->allocate(list.size()*sizeof(T)));
        // this->v_ = memoryPool::getInstance()->template allocate<T>(list.size());
        //memoryPool::getInstance()->template memCopy<T>(this->v_, const_cast<T*>(list.cdata()));
        memoryPool::getInstance()->memCopy((void*)this->v_, (void*)list.cdata());

        memPoolDebug("\tAllocating list %llu at block %llu\n",
                     reinterpret_cast<uint64>(this), reinterpret_cast<uint64>(this->v_));

    }
    else
    {
        this->size_ = 0;
        this->v_ = nullptr;

        memPoolDebug("\tAllocating empty list %llu\n", reinterpret_cast<uint64>(this));
    }
}

// * * * * * * * * * * * * * * * Destructors  * * * * * * * * * * * * * * * //

template<class T>
Foam::deviceList<T>::~deviceList()
{
    if (this->v_)
    {
        // memoryPool::getInstance()->template free<T>(this->v_);
        memoryPool::getInstance()->free((void*)this->v_);
        memPoolDebug("\tDeallocating list %llu at block %llu\n",
                            reinterpret_cast<uint64>(this), reinterpret_cast<uint64>(this->v_));
    }
    else
        memPoolDebug("\tDeallocating empty list %llu\n", reinterpret_cast<uint64>(this));

    this->clear();
}

// * * * * * * * * * * * * * Public Member Functions  * * * * * * * * * * * //

// Copies data into pool from OpenFOAM UList
template<class T>
void Foam::deviceList<T>::copy(const deviceList<T>& srcList, uint64 tgtOffset, uint64 srcOffset)
{
    if (this->v_)
        //memoryPool::getInstance()->template memCopy<T>(this->v_, srcList.cdata(), srcList.size(), tgtOffset, srcOffset);
        memoryPool::getInstance()->memCopy
        (
            (void*)this->v_, 
            (void*)srcList.cdata(),
            srcList.size()*sizeof(T),
            tgtOffset*sizeof(T),
            srcOffset*sizeof(T)
        );
}

// Copies data into pool from OpenFOAM UList
template<class T>
void Foam::deviceList<T>::copyIn(const UList<T>& srcList, uint64 nElements, uint64 offset)
{
    if (this->v_)
        memoryPool::getInstance()->copyIn
        (
            (void*)this->v_,
            (void*)srcList.cdata(),
            nElements*sizeof(T),
            offset*sizeof(T)
        );
        //memoryPool::getInstance()->template copyIn<T>(this->v_, srcList.cdata(), nElements, offset);
}

// Copies data into pool from array
template<class T>
void Foam::deviceList<T>::copyIn(const T* const srcData, uint64 nElements, uint64 offset)
{
    if (this->v_)
        // memoryPool::getInstance()->template copyIn<T>(this->v_, srcData, nElements, offset);
        memoryPool::getInstance()->copyIn
        (
            (void*)this->v_,
            (void*)srcData,
            nElements*sizeof(T),
            offset*sizeof(T)
        );
    //return;
}

// Copies data from pool into OpenFOAM UList
template<class T>
void Foam::deviceList<T>::copyOut(UList<T>& tgtList, uint64 nElements, uint64 offset) const
{
    if (this->v_)
        memoryPool::getInstance()->copyOut
        ((void*)this->v_,
         (void*) tgtList.data(),
         nElements*sizeof(T),
         offset*sizeof(T)
        );
        //memoryPool::getInstance()->template copyOut<T>(this->v_, tgtList.data(), nElements, offset);
    //return;
}

// Copies data from pool into tgtData
template<class T>
void Foam::deviceList<T>::copyOut(T* tgtData, uint64 nElements, uint64 offset) const
{
    if (this->v_)
        //memoryPool::getInstance()->template copyOut<T>(this->v_, tgtData, nElements, offset);
        memoryPool::getInstance()->copyOut
        (
            (void*)this->v_,
            (void*)tgtData,
            nElements*sizeof(T),
            offset*sizeof(T)
        );
}

// Set the memory to a value for each byte of specified memory
template<class T>
void Foam::deviceList<T>::memSet(T& value, uint64 nElements, uint64 offset)
{
    if (this->v_)
        //memoryPool::getInstance()->template memSet<T>(this->v_, value, nElements, offset);
        memoryPool::getInstance()->memSet
        (
            (void*)this->v_,
            (void *)&value,
            sizeof(T),
            nElements*sizeof(T),
            offset*sizeof(T)
        );
}

template<class T>
void Foam::deviceList<T>::resize_nocopy(const label size)
{
    if (this->size_ != size)
    {
        if (this->v_)
        {
            //memoryPool::getInstance()->template free<T>(this->v_);
            memoryPool::getInstance()->free((void*)this->v_);
        }
        this->clear();
        this->size_ = size;
        if (this->size_ < 0)
        {
            FatalErrorInFunction
                << "bad size " << size
                << abort(FatalError);
        }
        this->v_ = reinterpret_cast<T*>(memoryPool::getInstance()->allocate(size*sizeof(T)));
        // this->v_ = memoryPool::getInstance()->template allocate<T>(this->size_);
    }
}

template<class T>
Foam::Ostream& Foam::deviceList<T>::writeList
(
    Ostream& os,
    const label shortLen
) const
{
#ifdef have_cuda
    NotImplemented;
#else
    const deviceList<T>& list = *this;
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
#endif
}

template<class T>
Foam::Istream& Foam::deviceList<T>::readList
(
    Istream& is,
    const label shortLen
) const
{
    NotImplemented;
    return is;
}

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

// * * * * * * * * * * * * * * STL Member Functions  * * * * * * * * * * * * //

template<class T>
inline typename Foam::deviceList<T>::iterator
Foam::deviceList<T>::begin() noexcept
{
    return this->v_;
}

template<class T>
inline std::streamsize Foam::deviceList<T>::size_bytes() const noexcept
{
    return std::streamsize(size_)*sizeof(T);
}

// * * * * * * * * * * * * * * * Member Operators  * * * * * * * * * * * * * //

//- Copies data from one list to another already initialized
template<class T>
void Foam::deviceList<T>::operator=(const deviceList<T>& list)
{
    if (this == &list)
    {
        return;  // Self-assignment is a no-op
    }

    // Only assign field contents not ID
    if (this->v_)
        //memoryPool::getInstance()->template memCopy<T>(this->v_, const_cast<T*>(list.cdata()));
        memoryPool::getInstance()->memCopy((void*)this->v_, (void*)list.cdata());

}

//- Copies a constant value to the whole list
template<class T>
void Foam::deviceList<T>::operator=(const T& value)
{
    if (this->v_)
        //memoryPool::getInstance()->template memSet<T>(this->v_, value);
        memoryPool::getInstance()->memSet
        (
            (void*)this->v_,
            (const void*)&value,
            sizeof(T)
        );
}

// * * * * * * * * * * * *  Explicit Instantation  * * * * * * * * * * * * * //

template class Foam::deviceList<Foam::label>;
template class Foam::deviceList<Foam::scalar>;
template class Foam::deviceList<Foam::vector>;
template class Foam::deviceList<Foam::tensor>;
template class Foam::deviceList<char>;

template Foam::Ostream& Foam::operator<<(Foam::Ostream& os, const Foam::deviceList<Foam::scalar>& list);
template Foam::Ostream& Foam::operator<<(Foam::Ostream& os, const Foam::deviceList<Foam::vector>& list);
template Foam::Ostream& Foam::operator<<(Foam::Ostream& os, const Foam::deviceList<Foam::tensor>& list);

template Foam::Istream& Foam::operator>>(Foam::Istream& is, Foam::deviceList<Foam::scalar>& list);
template Foam::Istream& Foam::operator>>(Foam::Istream& is, Foam::deviceList<Foam::vector>& list);
template Foam::Istream& Foam::operator>>(Foam::Istream& is, Foam::deviceList<Foam::tensor>& list);

// ************************************************************************* //

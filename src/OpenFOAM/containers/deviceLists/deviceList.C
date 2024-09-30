/*---------------------------------------------------------------------------*\
-------------------------------------------------------------------------------
    Copyright (C) 2023-2024 CINECA
    Copyright (C) 2011-2016 OpenFOAM Foundation
    Copyright (C) 2017-2023 OpenCFD Ltd.
-------------------------------------------------------------------------------
License
    This file is part of zeptoFOAM.

    zeptoFOAM is free software: you can redistribute it and/or modify
    it under the terms of the GNU General Public License as published by
    the Free Software Foundation, either version 3 of the License, or
    (at your option) any later version.

    zeptoFOAM is distributed in the hope that it will be useful, but
    WITHOUT ANY WARRANTY; without even the implied warranty of MERCHANTABILITY
    or FITNESS FOR A PARTICULAR PURPOSE.  See the GNU General Public License
    for more details.

    You should have received a copy of the GNU General Public License
    along with zeptoFOAM.
    If not, see <http://www.gnu.org/licenses/>.

\*---------------------------------------------------------------------------*/

#include "deviceList.H"
#include "error.H"

#include <type_traits>

namespace Foam
{
    defineTemplateTypeNameAndDebug(deviceList<label>,  0);
    defineTemplateTypeNameAndDebug(deviceList<scalar>, 0);
    defineTemplateTypeNameAndDebug(deviceList<vector>, 0);
    defineTemplateTypeNameAndDebug(deviceList<tensor>, 0);
    defineTemplateTypeNameAndDebug(deviceList<char>, 0);
}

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
        this->v_ = reinterpret_cast<T*>
        (
            MemoryPool::getInstance()->allocate(size*sizeof(T))
        );
        if (srcData)
            MemoryPool::getInstance()->copyIn((void*)this->v_, (void*)srcData);

        DebugInFunction
            << " Allocating list "<< reinterpret_cast<uint64_t>(this)
            << " at block "<< reinterpret_cast<uint64_t>(this->v_) <<endl;
    }
    else
    {
        this->size_ = 0;
        this->v_ = nullptr;

        DebugInFunction
            << "Allocating empty list " << reinterpret_cast<uint64_t>(this) << endl;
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
        this->v_ = reinterpret_cast<T*>(MemoryPool::getInstance()->allocate(size*sizeof(T)));
        this->memSet(value);

        DebugInFunction
            << " Allocating list "<< reinterpret_cast<uint64_t>(this)
            << " at block "<< reinterpret_cast<uint64_t>(this->v_) <<endl;
    }
    else
    {
        this->size_ = 0;
        this->v_ = nullptr;

        DebugInFunction
            << "Allocating empty list " << reinterpret_cast<uint64_t>(this) << endl;
    }
}

//- Construct with given size initializing all elements to constant int value of zero
template<class T>
Foam::deviceList<T>::deviceList(const label size, const Foam::zero)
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
        this->v_ = reinterpret_cast<T*>(MemoryPool::getInstance()->allocate(size*sizeof(T)));
        MemoryPool::getInstance()->memSet((void*)this->v_,Zero);

        DebugInFunction
            << " Allocating list "<< reinterpret_cast<uint64_t>(this)
            << " at block "<< reinterpret_cast<uint64_t>(this->v_) <<endl;
    }
    else
    {
        this->size_ = 0;
        this->v_ = nullptr;
        DebugInFunction
            << "Allocating empty list " << reinterpret_cast<uint64_t>(this) << endl;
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
        this->v_ = reinterpret_cast<T*>(MemoryPool::getInstance()->allocate(list.size()*sizeof(T)));
        MemoryPool::getInstance()->memCopy((void*)this->v_, (void*)list.cdata());

        DebugInFunction
            << " Allocating list "<< reinterpret_cast<uint64_t>(this)
            << " at block "<< reinterpret_cast<uint64_t>(this->v_) <<endl;
    }
    else
    {
        this->size_ = 0;
        this->v_ = nullptr;

        DebugInFunction
            << "Allocating empty list " << reinterpret_cast<uint64_t>(this) << endl;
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
        this->v_ = reinterpret_cast<T*>(MemoryPool::getInstance()->allocate(list.size()*sizeof(T)));
        MemoryPool::getInstance()->memCopy((void*)this->v_, (void*)list.cdata());

        DebugInFunction
            << " Allocating list "<< reinterpret_cast<uint64_t>(this)
            << " at block "<< reinterpret_cast<uint64_t>(this->v_) <<endl;
    }
    else
    {
        this->size_ = 0;
        this->v_ = nullptr;

        DebugInFunction
            << "Allocating empty list " << reinterpret_cast<uint64_t>(this) << endl;
    }
}

// * * * * * * * * * * * * * * * Destructors  * * * * * * * * * * * * * * * //

template<class T>
Foam::deviceList<T>::~deviceList()
{
    if (this->v_)
    {
        MemoryPool::getInstance()->free((void*)this->v_);
        DebugInFunction
            << " Deallocating list "<< reinterpret_cast<uint64_t>(this)
            << " at block "<< reinterpret_cast<uint64_t>(this->v_) <<endl;
        this->v_ = nullptr;
        this->size_ = 0;
    }
    else
        DebugInFunction
            << "Deallocating empty list "
            << reinterpret_cast<uint64_t>(this) << endl;

}

// * * * * * * * * * * * * * Public Member Functions  * * * * * * * * * * * //

// Copies data into pool from OpenFOAM UList
template<class T>
void Foam::deviceList<T>::copy(const deviceList<T>& srcList, uint64_t tgtOffset, uint64_t srcOffset)
{
    if (this->v_)
        MemoryPool::getInstance()->memCopy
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
void Foam::deviceList<T>::copyIn(const UList<T>& srcList, uint64_t nElements, uint64_t offset)
{
    if (this->v_)
        MemoryPool::getInstance()->copyIn
        (
            (void*)this->v_,
            (void*)srcList.cdata(),
            nElements*sizeof(T),
            offset*sizeof(T)
        );
}

// Copies data into pool from array
template<class T>
void Foam::deviceList<T>::copyIn(const T* const srcData, uint64_t nElements, uint64_t offset)
{
    if (this->v_)
        MemoryPool::getInstance()->copyIn
        (
            (void*)this->v_,
            (void*)srcData,
            nElements*sizeof(T),
            offset*sizeof(T)
        );
}

// Copies data from pool into OpenFOAM UList
template<class T>
void Foam::deviceList<T>::copyOut(UList<T>& tgtList, uint64_t nElements, uint64_t offset) const
{
    if (this->v_)
        MemoryPool::getInstance()->copyOut
        ((void*)this->v_,
         (void*) tgtList.data(),
         nElements*sizeof(T),
         offset*sizeof(T)
        );
}

// Copies data from pool into tgtData
template<class T>
void Foam::deviceList<T>::copyOut(T* tgtData, uint64_t nElements, uint64_t offset) const
{
    if (this->v_)
        MemoryPool::getInstance()->copyOut
        (
            (void*)this->v_,
            (void*)tgtData,
            nElements*sizeof(T),
            offset*sizeof(T)
        );
}

// Set the memory to a value for each byte of specified memory
template<class T>
void Foam::deviceList<T>::memSet(const T& value, uint64_t nElements, uint64_t offset)
{
    if (!this->v_)
        return;

    if constexpr(std::is_integral<T>::value && (sizeof(label)==sizeof(int)))
    {
        MemoryPool::getInstance()->memSet
        (
            (void*)this->v_,
            static_cast<int>(value),
            nElements*sizeof(T),
            offset*sizeof(T)
        );
    }
    else if (value == pTraits<T>::zero)
    {
        MemoryPool::getInstance()->memSet
        (
            (void*)this->v_,
            0,
            nElements*sizeof(T),
            offset*sizeof(T)
        );
    }
    else if (value == pTraits<T>::one)
    {
        typedef typename pTraits<T>::cmptType oneType;

        if constexpr(std::is_same<oneType,scalar>::value)
        {
            MemoryPool::getInstance()->memSetScalarOne
            (
                (void*)this->v_,
                nElements*sizeof(T),
                offset*sizeof(T)
            );
        }
        else if constexpr(std::is_same<oneType,label>::value && (sizeof(label)==sizeof(int)))
        {
            MemoryPool::getInstance()->memSet
            (
                (void*)this->v_,
                1,
                nElements*sizeof(T),
                offset*sizeof(T)
            );
        }
        else
        {
            MemoryPool::getInstance()->memSet
            (
                (void*)this->v_,
                (const void*)&value,
                sizeof(T),
                nElements*sizeof(T),
                offset*sizeof(T)
            );
        }

    }
    else
    {
        MemoryPool::getInstance()->memSet
        (
            (void*)this->v_,
            (const void*)&value,
            sizeof(T),
            nElements*sizeof(T),
            offset*sizeof(T)
        );
    }
}

template<class T>
void Foam::deviceList<T>::resize_nocopy(const label size)
{
    if (this->size_ != size)
    {
        if (this->v_)
        {
            MemoryPool::getInstance()->free((void*)this->v_);
        }
        this->clear();
        this->size_ = size;
        if (this->size_ < 0)
        {
            FatalErrorInFunction
                << "bad size " << size
                << abort(FatalError);
        }
        this->v_ = reinterpret_cast<T*>(MemoryPool::getInstance()->allocate(size*sizeof(T)));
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
    NotImplemented; //copy the list before in a temp on host and then output
    return os;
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

    if (this->v_)
    {
        MemoryPool::getInstance()->free(this->v_);
        this->v_ = nullptr;
    }
    this->size_ = 0;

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

template<class T>
void Foam::deviceList<T>::transfer(deviceList<T>& list)
{
    if (this == &list)
    {
        return;  // Self-assignment is a no-op
    }

    // Clear and swap
    clear();
    this->size_ = list.size_;
    this->v_ = list.v_;

    list.size_ = 0;
    list.v_ = nullptr;
}
// * * * * * * * * * * * * * * STL Member Functions  * * * * * * * * * * * * //

template<class T>
inline typename Foam::deviceList<T>::iterator
Foam::deviceList<T>::begin() noexcept
{
    return this->v_;
}

//- Return const_iterator to begin traversing the constant UList
template<class T>
inline typename Foam::deviceList<T>::const_iterator Foam::deviceList<T>::begin() const noexcept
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
        MemoryPool::getInstance()->memCopy((void*)this->v_, (void*)list.cdata());

}

//- Copies a constant value to the whole list
template<class T>
void Foam::deviceList<T>::operator=(const T& value)
{
    this->memSet(value);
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

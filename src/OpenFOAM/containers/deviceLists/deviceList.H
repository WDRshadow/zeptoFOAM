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

Class
    Foam::deviceList

Description
    A 1D array of objects of type \<T\>, stored only on GPU


SourceFiles
    deviceList.H
    deviceList.C


\*---------------------------------------------------------------------------*/

#ifndef Foam_deviceList_H
#define Foam_deviceList_H

#include "bool.H"
#include "label.H"
#include "uLabel.H"
#include "scalar.H"
#include "vector.H"
#include "tensor.H"
#include "zero.H"
#include "one.H"
#include "typeInfo.H"
#include <iterator>
#include "UList.H"

#include "MemoryPool.H"


// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

namespace Foam
{

// Forward Declarations
template<class T> class deviceList;

// Common list types
typedef deviceList<bool>  deviceBoolList;       //!< A List of bools
typedef deviceList<char>  deviceCharList;       //!< A List of chars
typedef deviceList<label> deviceLabelList;      //!< A List of labels


/*---------------------------------------------------------------------------*\
                           Class List Declaration
\*---------------------------------------------------------------------------*/

template<class T>
class deviceList
{

public:
    // Static Data
        TypeName("deviceList");

    //- The value type the list contains
            typedef T value_type;

    //- Construct with given size initializing from array
        deviceList(const label size = 0, const T* srcData = nullptr);

    //- Construct with given size initializing all elements to constant value
        deviceList(const label size, const T value);

    //- Construct with given size initializing all elements to Zero
        deviceList(const label size, const Foam::zero);

    //- Copy constructor
        deviceList(const deviceList<T>& list);

    //- Copy constructor, reuse
        deviceList(deviceList<T>& list, bool reuse);

    //- Destructor
        ~deviceList();

    // Member Functions

        // Copies data into pool from pool
        virtual void copy(const deviceList<T>& srcList, uint64_t tgtOffset = 0, uint64_t srcOffset = 0);

        // Copies data into pool from OpenFOAM UList
        virtual void copyIn(const UList<T>& srcList, uint64_t nElements = 0, uint64_t offset = 0);

        // Copies data into pool from array
        virtual void copyIn(const T* const srcData, uint64_t nElements = 0, uint64_t offset = 0);

        // Copies data from pool into OpenFOAM UList
        virtual void copyOut(UList<T>& tgtList, uint64_t nElements = 0, uint64_t offset = 0) const;

        // Copies data from pool into tgtData
        virtual void copyOut(T* tgtData, uint64_t nElements = 0, uint64_t offset = 0) const;

        // Set the memory to a value for each byte of specified memory
        virtual void memSet(const T& value, uint64_t nElements = 0, uint64_t offset = 0);

        //- Adjust allocated size of list \b without necessarily
        //  retaining old content.
        //  If no reallocation is required, the contents remain untouched.
        //  Otherwise the contents will be uninitialized.
        void resize_nocopy(const label size);

        //- Transfer the contents of the argument List into this list
        //- and annul the argument list
        void transfer(deviceList<T>& list);

        //- Write List, with line-breaks in ASCII when length exceeds shortLen.
        //  Using '0' suppresses line-breaks entirely.
        Ostream& writeList(Ostream& os, const label shortLen=0) const;

        //- Read List, with line-breaks in ASCII when length exceeds shortLen.
        //  Using '0' suppresses line-breaks entirely.
        Istream& readList(Istream& is, const label shortLen=0) const;

        // STL type definitions

        //- Clear the list, i.e. set size to zero
        void clear();

        inline const label& size() const
        {
            return size_;
        }

        // Return const pointer to list data
        inline const T* cdata() const
        {
           return const_cast<const T*>(v_);
        }

        //- Return pointer to the underlying array serving as data storage,
        //  reinterpreted as byte data
        //  \note Only meaningful for contiguous data
        inline const char* cdata_bytes() const noexcept
        {
            return reinterpret_cast<const char*>(v_);
        }

        //- Return pointer to the underlying array serving as data storage,
        //  reinterpreted as byte data
        //  \note Only meaningful for contiguous data
        inline char* data_bytes() noexcept
        {
            return reinterpret_cast<char*>(v_);
        }

        // Return pointer to list data
        inline T* data()
        {
            return v_;
        }

        //- Number of contiguous bytes for the List data.
        //  \note Only meaningful for contiguous data
        inline std::streamsize size_bytes() const noexcept;

        //- Number of contiguous bytes for the List data,
        //- runtime FatalError if type is not contiguous
        std::streamsize byteSize() const;

    // STL type definitions

        //- Random access iterator for traversing a UList
        typedef T* iterator;

        //- Random access iterator for traversing a UList
        typedef const T* const_iterator;

        // Random access iterator (non-const)
        //- Return an iterator to begin traversing the UList
        inline iterator begin() noexcept
        {
            return this->v_;
        };

        //- Return const_iterator to begin traversing the constant UList
        inline const_iterator begin() const noexcept
        {
            return this->v_;
        };

   // Member Operators

        //- Return element of UList
        inline T& operator[](const label i)
        {
            // checkIndex(i);
#ifdef have_cuda
            NotImplemented;
#else
            return this->v_[i];
#endif
        }

        //- Return element of constant UList
        //  \note bool specialization adds lazy evaluation so reading an
        //       out-of-range element returns false without ill-effects
        inline const T& operator[](const label i) const
        {
            // checkIndex(i);
#ifdef have_cuda
            NotImplemented;
#else
            return this->v_[i];
#endif
        }

        //- Copies data from one list to another already initialized
        void operator=(const deviceList<T>& list);

        //- Copies a constant value to the whole list
        void operator=(const T& value);

protected:
    // Protected Data

    //- Number of elements in List (on both cpu and GPU)
    label size_;

    //- Non-const vector of values of type T
    T* __restrict__ v_;

};

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

//- Write List to Ostream, as per UList::writeList() with default length.
//  The default short-length is given by Detail::ListPolicy::short_length
template<class T>
Ostream& operator<<(Ostream& os, const deviceList<T>& list)
{
#ifdef have_cuda
    List<T> tmpList(list.size());
    list.copyOut(tmpList.data(), static_cast<uint64_t>(list.size()));
    os << tmpList;
    return os;
#else
    return list.writeList(os, Detail::ListPolicy::short_length<T>::value);
#endif
}

template<class T>
Istream& operator>>(Istream& is, deviceList<T>& list)
{
    List<T> tmpList(list.size());
    is >> tmpList;
    list.copyIn(tmpList.cdata(), static_cast<uint64_t>(list.size()));
    return is;
}


} // End namespace Foam

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

#endif

// ************************************************************************* //



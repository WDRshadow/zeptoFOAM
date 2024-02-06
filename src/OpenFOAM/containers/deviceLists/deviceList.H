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
#include <iterator>
#include "UList.H"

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

    //- Construct with size and data source
        deviceList(const label size = 0);

    //- Destructor
        ~deviceList();

    // Member Functions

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

        // Return pointer to source data
        inline T* srcData()
        {
            return srcData_;
        }

        // Return const pointer to source data
        inline const T* srcData() const
        {
            return srcData_;
        }

        ////- Access last element of the list, position [size()-1]
        //inline T& back();

        ////- Access last element of the list, position [size()-1]
        //inline const T& back() const;

        //- Number of contiguous bytes for the List data.
        //  \note Only meaningful for contiguous data
        inline std::streamsize size_bytes() const noexcept;

        //- Number of contiguous bytes for the List data,
        //- runtime FatalError if type is not contiguous
        std::streamsize byteSize() const;

        // STL type definitions

            //- Random access iterator for traversing a UList
            typedef T* iterator;

            // Random access iterator (non-const)

            //- Return an iterator to begin traversing the UList
            inline iterator begin() noexcept;

protected:
    // Protected Data

    //- Number of elements in List (on both cpu and GPU)
    label size_;

    //- Non-const vector of values of type T
    T* __restrict__ v_;

};

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

} // End namespace Foam

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

#endif

// ************************************************************************* //



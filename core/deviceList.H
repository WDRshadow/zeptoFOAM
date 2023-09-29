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

Class
    Foam::gpuList

Description
    A 1D array of objects of type \<T\>, stored only on GPU


SourceFiles
    deviceList.C


\*---------------------------------------------------------------------------*/

#ifndef Foam_gpuList_H
#define Foam_gpuList_H

#include "scalar.H"
#include "vector.H"
#include "bool.H"
#include "label.H"
#include "uLabel.H"
#include "zero.H"
#include "one.H"
#include <iterator>

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

namespace Foam
{

// Forward Declarations
template<class T> class gpuList;

// Common list types
typedef gpuList<bool> gpuBoolList;        //!< A List of bools
typedef gpuList<char> gpuCharList;        //!< A List of chars
typedef gpuList<label> gpuLabelList;      //!< A List of labels


/*---------------------------------------------------------------------------*\
                           Class List Declaration
\*---------------------------------------------------------------------------*/

template<class T>
class gpuList
{

public:
    //- Default constructor
        gpuList();

    //- Construct with given size initializing all elements to zero (device only)
        gpuList(const label len, const Foam::zero);

    //- Destructor
        ~gpuList();

    // Member Functions

        //- Clear the list, i.e. set size to zero
        void clear();

        inline const label& gpuSize() const
        {
            return size_;
        }

        // inline const T* gpucdata() const
        // {
        //    return v_;
        // }

        inline T* gpudata()
        {
            return v_; 
        }

     // STL type definitions

        //- Random access iterator for traversing a UList
        typedef T* iterator;

     // Random access iterator (non-const)

        //- Return an iterator to begin traversing the UList
        inline iterator begin() noexcept;

private:
    // Private Data

        //- Number of elements in List (on both CPU and GPU)
        label size_;

	//- Non-const vector of values of type T on GPU only
	T* __restrict__ v_;
};

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

} // End namespace Foam

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

#endif

// ************************************************************************* //



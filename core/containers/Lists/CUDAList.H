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

Class
    Foam::CUDAList

Description
    A 1D array of objects of type \<T\>, stored on a CPU memory pool


SourceFiles
    CUDAList.C


\*---------------------------------------------------------------------------*/

#ifdef HAVE_CUDA
// ************************************************************************* //

#ifndef Foam_CUDAList_H
#define Foam_CUDAList_H

#include "deviceList.H"
#include "CUDAMemoryPool.H"

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

namespace Foam
{

// Forward Declarations
template<class T> class CUDAList;

// Common list types
typedef CUDAList<bool>  CUDABoolList;        //!< A List of bools
typedef CUDAList<char>  CUDACharList;        //!< A List of chars
typedef CUDAList<label> CUDALabelList;      //!< A List of labels

/*---------------------------------------------------------------------------*\
                           Class CUDAList Declaration
\*---------------------------------------------------------------------------*/

template<class T>
class CUDAList:
    public deviceList<T>
{

public:
    //- Default constructor
        CUDAList(CUDAMemoryPool& pool);

    //- Construct with given size initializing from array
        CUDAList(CUDAMemoryPool& pool, const label len, T* srcData = nullptr);

    //- Construct with given size initializing all elements to constant value
        CUDAList(CUDAMemoryPool& pool, const label len, T value);

    //- Destructor
        ~CUDAList();

    // Member Functions

         //- Clear the list, i.e. set size to zero
         void clear();

    //     inline const label& deviceSize() const
    //     {
    //         return size_;
    //     }

    //     // inline const T* devicecdata() const
    //     // {
    //     //    return v_;
    //     // }

    //     inline T* devicedata()
    //     {
    //         return v_;
    //     }

    //  // STL type definitions

    //     //- Random access iterator for traversing a UList
    //     typedef T* iterator;

    //  // Random access iterator (non-const)

    //     //- Return an iterator to begin traversing the UList
    //     inline iterator begin() noexcept;

private:
    // Private Data

    // Memory pool
    CUDAMemoryPool& pool_;

};

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

} // End namespace Foam

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

#endif

// ************************************************************************* //
#endif

// ************************************************************************* //


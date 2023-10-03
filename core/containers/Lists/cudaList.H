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
    Foam::cudaList

Description
    A 1D array of objects of type \<T\>, stored on a cpu memory pool


SourceFiles
    cudaList.C


\*---------------------------------------------------------------------------*/

#ifdef have_cuda
// ************************************************************************* //

#ifndef Foam_cudaList_H
#define Foam_cudaList_H

#include "deviceList.H"
#include "cudaMemoryPool.H"

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

namespace Foam
{

// Forward Declarations
template<class T> class cudaList;

// Common list types
typedef cudaList<bool>  cudaBoolList;        //!< A List of bools
typedef cudaList<char>  cudaCharList;        //!< A List of chars
typedef cudaList<label> cudaLabelList;      //!< A List of labels

/*---------------------------------------------------------------------------*\
                           Class cudaList Declaration
\*---------------------------------------------------------------------------*/

template<class T>
class cudaList:
    public deviceList<T>
{

public:
    //- Default constructor
        cudaList(cudaMemoryPool& pool, const word& listName);

    //- Construct with given size initializing from array
        cudaList(cudaMemoryPool& pool, const word& listName, const label len, T* srcData = nullptr);

    //- Construct with given size initializing all elements to constant value
        cudaList(cudaMemoryPool& pool, const word& listName, const label len, T value);

    //- Destructor
        ~cudaList();

    // Member Functions

        //- Clear the list, i.e. set size to zero
        void clear();

        // Copies data in pool from previously set srcData_
        void copyIn(uint64 nElements = 0, uint64 offset = 0);

        // Copies data in pool from srcData
        void copyIn(T* srcData, uint64 nElements = 0, uint64 offset = 0);

        // Copies data from pool into previously set srcData_
        void copyOut(uint64 nElements = 0, uint64 offset = 0);

        // Copies data from pool into tgtData
        void copyOut(T* tgtData, uint64 nElements = 0, uint64 offset = 0);

        // Set the memory to a value for each byte of specified memory
        void memSet(T& value, uint64 nElements = 0, uint64 offset = 0);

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
    cudaMemoryPool& pool_;

};

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

} // End namespace Foam

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

#endif

// ************************************************************************* //
#endif

// ************************************************************************* //


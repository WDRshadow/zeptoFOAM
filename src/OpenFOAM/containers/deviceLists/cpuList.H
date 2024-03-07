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
    Foam::cpuList

Description
    A 1D array of objects of type \<T\>, stored on a cpu memory pool


SourceFiles
    cpuList.H
    cpuList.C


\*---------------------------------------------------------------------------*/

#ifndef Foam_cpuList_H
#define Foam_cpuList_H

#include "deviceList.H"
#include "cpuMemoryPool.H"

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

namespace Foam
{

// Forward Declarations
template<class T> class cpuList;

// Common list types
typedef cpuList<bool>  cpuBoolList;        //!< A List of bools
typedef cpuList<char>  cpuCharList;        //!< A List of chars
typedef cpuList<label> cpuLabelList;       //!< A List of labels

/*---------------------------------------------------------------------------*\
                           Class cpuList Declaration
\*---------------------------------------------------------------------------*/

template<class T>
class cpuList:
    public deviceList<T>
{

public:

    //- Construct with given size initializing from array
        cpuList(const label size = 0, const T* srcData = nullptr);

    //- Construct with given size initializing all elements to constant value
        cpuList(const label size, const T value);

    //- Copy constructor
        cpuList(const cpuList<T>& list);

    //- Copy constructor, reuse
        cpuList(cpuList<T>& list, bool reuse);

    //- Destructor
        ~cpuList();

    // Member Functions

        // Copies data into pool from pool
        virtual void copy(const cpuList<T>& srcList, uint64 tgtOffset = 0, uint64 srcOffset = 0);
        
        // Copies data into pool from OpenFOAM UList
        virtual void copyIn(const UList<T>& srcList, uint64 nElements = 0, uint64 offset = 0);

        // Copies data into pool from array
        virtual void copyIn(const T* const srcData, uint64 nElements = 0, uint64 offset = 0);

        // Copies data from pool into OpenFOAM UList
        virtual void copyOut(UList<T>& tgtList, uint64 nElements = 0, uint64 offset = 0) const;

        // Copies data from pool into tgtData
        virtual void copyOut(const T* tgtData, uint64 nElements = 0, uint64 offset = 0) const;

        // Set the memory to a value for each byte of specified memory
        virtual void memSet(T& value, uint64 nElements = 0, uint64 offset = 0);

        //- Adjust allocated size of list \b without necessarily
        //  retaining old content.
        //  If no reallocation is required, the contents remain untouched.
        //  Otherwise the contents will be uninitialized.
        void resize_nocopy(const label size);

        //- Write List, with line-breaks in ASCII when length exceeds shortLen.
        //  Using '0' suppresses line-breaks entirely.
        Ostream& writeList(Ostream& os, const label shortLen=0) const;
        // STL type definitions

    // Member Operators

        //- Return element of UList
        inline T& operator[](const label i)
        {
            // checkIndex(i);
            return this->v_[i];
        }

        //- Return element of constant UList
        //  \note bool specialization adds lazy evaluation so reading an
        //       out-of-range element returns false without ill-effects
        inline const T& operator[](const label i) const
        {
            // checkIndex(i);
            return this->v_[i];
        }

        //- Copies data from one list to another already initialized
        void operator=(const cpuList<T>& list);

        //- Copies a constant value to the whole list
        void operator=(const T& value);

private:
    // Private Data

};

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

//- Write List to Ostream, as per UList::writeList() with default length.
//  The default short-length is given by Detail::ListPolicy::short_length
template<class T>
Ostream& operator<<(Ostream& os, const cpuList<T>& list)
{
    return list.writeList(os, Detail::ListPolicy::short_length<T>::value);
}
} // End namespace Foam

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

#endif

// ************************************************************************* //



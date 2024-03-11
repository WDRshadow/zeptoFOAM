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
    cudaMemoryPoolExecutor

Description
    cuda Visitor of the fixedSizeMemoryPool class

SourceFiles
    cudaMemoryPoolExecutor.H
    cudaMemoryPoolExecutor.C
*/


#ifndef cuda_Memory_Pool_Executor_H
#define cuda_Memory_Pool_Executor_H

#include <iostream>
#include "error.H"

namespace Foam
{

class cudaMemoryPoolExecutor
{
public:

    cudaMemoryPoolExecutor() {};

    ~cudaMemoryPoolExecutor() {};

    label memAlignBytes() const 
    {
        return 16; // Check value
    }

    template<typename T>
    T* alloc(uint64 size) const
    {
        // cudaMallc...
        // return new T[size];
    };

    template<typename T>
    void clear(T* v) const
    {
	// cudaFree
        // delete [] v;
    };

    template<typename T, typename V>
    void memCopy(T* head, const V* v, uint64 size) const
    {
	// cudaMemCpy
	// std::memcpy(static_cast<void*>(head), 
	// 	    static_cast<const void*>(v), 
	// 	    static_cast<size_t>(size));
    };

    template<typename T>
    void memSet(T* v, const label size, const T& value) const
    {
	// cudaMetSet and cudaZeroMemSet (optimisation)
        // std::fill_n(v, size, value);
    }
};

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

} // End namespace Foam

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

#endif

// ************************************************************************* //


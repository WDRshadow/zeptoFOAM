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
    cudaMemoryPool

Description
    A naive implementation of a memory pool on host memory

SourceFiles
    MemoryPool.H
    cudaMemoryPool.H
    cudaMemoryPool.C

#include "MemoryPool.H"
#include "error.H"
*/

#ifdef have_cuda
// ************************************************************************* //

#ifndef cuda_Memory_Pool_H
#define cuda_Memory_Pool_H

#include "MemoryPool.H"

namespace Foam
{

/*---------------------------------------------------------------------------*\
                           Class cudaMemoryPool Declaration
\*---------------------------------------------------------------------------*/

class cudaMemoryPool:
    public MemoryPool
{

private:
    // Unique instance of this class
    static cudaMemoryPool* instance;

    // Private constructor to prevent instancing
    cudaMemoryPool(uint64 estimatedNumBytes = 134217728);

public:

    // new function
    template<typename T>
    T* allocate(uint64 size, T* ptr = nullptr);

    // free function
    template<typename T = char>
    void free(T* ptr);

    // Push function
    template<typename T>
    T* push(word name, uint64 size, T* ptr = nullptr);

    // Create alias at position originPtr in the memory pool
    template<typename T>
    T* createAlias(word name, uint64 size, T* originPtr, T* ptr = nullptr);

    // Create alias  at position ptr(originName)+offset
    template<typename T>
    T* createAlias(word name, uint64 size, word originName, uint64 offset = 0, T* ptr = nullptr);

    // Pop function
    void pop(word name);

    // Returns size of array (in bytes if type not specified)
    template<typename T = char>
    uint64 arraySize(word name);

    // Returns pointer to array
    template<typename T>
    T* ptr(word name);

    // Copies data in pool
    template<typename T>
    void copyIn(word name, T* ptr, uint64 nElements = 0, uint64 offset = 0);

    // Copies data from pool
    template<typename T>
    void copyOut(word name, T* ptr, uint64 nElements = 0, uint64 offset = 0);

    // Set the memory to a value for each byte of specified memory
    template<typename T>
    void memSet(word name, T& value, uint64 nElements = 0, uint64 offset = 0);

    // Copies data in pool
    template<typename T>
    void copyIn(T* poolPtr, T* ptr, uint64 nElements = 0, uint64 offset = 0);

    // Copies data from pool
    template<typename T>
    void copyOut(T* poolPtr, T* ptr, uint64 nElements = 0, uint64 offset = 0);

    // Set the memory to a value for each byte of specified memory
    template<typename T>
    void memSet(T* poolPtr, T& value, uint64 nElements = 0, uint64 offset = 0);

    /* Static access method (first call). */
    static cudaMemoryPool* getInstance(uint64 estimatedNumBytes);

    /* Static access method. */
    static cudaMemoryPool* getInstance();

};

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

} // End namespace Foam

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

#endif

// ************************************************************************* //
#endif

// ************************************************************************* //

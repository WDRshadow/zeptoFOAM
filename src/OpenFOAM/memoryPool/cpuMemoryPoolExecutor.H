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
    cpuMemoryPoolExecutor

Description
    cpu Visitor of the fixedSizeMemoryPool class

SourceFiles
    cpuMemoryPoolExecutor.H
    cpuMemoryPoolExecutor.C
*/


#ifndef cpu_Memory_Pool_Executor_H
#define cpu_Memory_Pool_Executor_H

#include <iostream>
#include "memCopyKind.H"
#include "error.H"

namespace Foam
{

class cpuMemoryPoolExecutor
{
public:

    cpuMemoryPoolExecutor() {};

    ~cpuMemoryPoolExecutor() {};

    label memAlignBytes() const
    {
        return 8;
    }

    template<typename T>
    T* alloc(uint64 size) const
    {   
        char* ptr = new char[size];
        return static_cast<T*>(ptr);
    };

    template<typename T>
    void clear(T* ptr) const
    {
        delete [] ptr;
    };

    template<typename T, typename V>
    void memCopy(T* dst, const V* src, uint64 size, memCopyKind kind) const
    {
        std::memcpy(static_cast<void*>(dst),
                    static_cast<const void*>(src),
                    static_cast<size_t>(size));
    };

    template<typename T>
    void memSet(T* ptr, const label size, const T& value) const
    {
        std::fill_n(ptr, size, value);
    }
};

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

} // End namespace Foam

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

#endif

// ************************************************************************* //


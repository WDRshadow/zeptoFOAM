/*---------------------------------------------------------------------------*\
-------------------------------------------------------------------------------
    Copyright (C) 2023-2024 CINECA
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

#include "MemoryPool.H"
#ifdef have_umpire
    #include "umpireMemoryPool.H"
#endif
#include "fixedSizeMemoryPool.H"
#include "dummyFixedSizeMemoryPool.H"

namespace Foam
{
    defineTypeNameAndDebug(MemoryPool,  0);
}

/* Null, because instance will be initialized on demand. */
Foam::MemoryPool* Foam::MemoryPool::instance = 0;

Foam::MemoryPool* Foam::MemoryPool::getInstance(uint64_t estimatedNumBytes)
{
    if (instance == 0)
    {
        #ifdef have_umpire
        instance = new Foam::umpireMemoryPool(estimatedNumBytes);
        #else
        //instance = new Foam::fixedSizeMemoryPool(estimatedNumBytes);
        instance = new Foam::dummyFixedSizeMemoryPool(estimatedNumBytes);
        #endif
    }
    return instance;
}

Foam::MemoryPool* Foam::MemoryPool::getInstance()
{
    return instance;
}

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

Application
    NewDictSelector

Group
    unitTests

Description
    Unit test to verify that MemoryPool New selector with dictionary argument
    returns always the same instance.

\*---------------------------------------------------------------------------*/
#include "word.H"
#include "argList.H"
#include "MemoryPool.H"
#include "IOstreams.H"
#include "Fstream.H"
#include "Time.H"
#include "dictionary.H"
#include "autoPtr.H"

#include <cassert>

using namespace Foam;

int main(int argc, char *argv[] )
{
    
    fileName dictFileName = "memoryPoolDict";
    autoPtr<IFstream> dictFile(new IFstream(dictFileName));
    if (!dictFile().good())
    {
        FatalErrorInFunction
            << "Cannot open file " << dictFileName
            << exit(FatalError, 1);
    }

    // Read but preserve headers
    dictionary dict(dictFile(), true);

    MemoryPool* pool
    (
        MemoryPool::New(dict)
    );

    MemoryPool* poolPtr
    (
        MemoryPool::New(dict)
    );
    assert(poolPtr == pool);
    Info << " calling New return the same instance" << endl;


    return 0;
}

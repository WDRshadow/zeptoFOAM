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
    memberFunctions

Group
    unitTests

Description
    Unit test to verify that MemoryPool member functions work.

\*---------------------------------------------------------------------------*/
#include "word.H"
#include "scalar.H"
#include "argList.H"
#include "MemoryPool.H"
#include "IOstreams.H"
#include "Fstream.H"
#include "Time.H"
#include "dictionary.H"
#include "autoPtr.H"

#include <cassert>

using namespace Foam;

void checkCopyInCopyOut(label size, label offset)
{
    MemoryPool* pool = MemoryPool::getInstance();
    int* inputBuf = new int[size];
    int* outputBuf = new int[size];
    std::fill_n(inputBuf, size, 0);
    int* buf = static_cast<int*>(pool->allocate(size*sizeof(int)));

    pool->copyIn(
        static_cast<void*>(buf),
        static_cast<void*>(inputBuf)
    );

    pool->copyOut(
        static_cast<void*>(buf),
        static_cast<void*>(outputBuf) 
    );
    
    for (size_t i = 0; i < size; i++)
    {
        assert(inputBuf[i] == outputBuf[i]);
    }
    Info << "check copyIn and copyOut functions" << endl;
    
    //check copyIn and copyOut with offset

    std::fill_n(inputBuf, size, 0);
    pool->copyIn(
        static_cast<void*>(buf),
        static_cast<void*>(inputBuf),
        (size-offset)*sizeof(int),
        offset*sizeof(int)
    );

    pool->copyOut(
        static_cast<void*>(buf),
        static_cast<void*>(outputBuf),
        (size - offset)*sizeof(int),
        offset*sizeof(int)
    );
    
    for (size_t i = offset; i < size; i++)
    {
        assert(inputBuf[i] == outputBuf[i]);
    }
    Info << "check copyIn and copyOut functions with offset" << endl; 

    pool->free(buf);
    delete inputBuf, outputBuf;
}

void checkIntegerMemSet(label size,label offset)
{
    MemoryPool* pool = MemoryPool::getInstance();
    int* buf = static_cast<int*>(pool->allocate(size*sizeof(int)));
    // check integer memset
    int* inTmp = new int[size];
    int* outTmp = new int[size];
    std::fill_n(inTmp,size,0);
    pool->memSet(buf,0);
    pool->copyOut(buf,outTmp);
    
    for (size_t i = 0; i < size; i++)
    {
        assert(inTmp[i] == outTmp[i]);
    }
    Info << "check integer memset" << endl;
    // check integer memset with offset
    delete outTmp;
    outTmp = new int[size];
    pool->memSet(
        buf,
        0,
        (size-offset)*sizeof(int),
        offset*sizeof(int)
    );
    pool->copyOut(buf,outTmp);
    
    for (size_t i = offset; i < size; i++)
    {
        assert(inTmp[i] == outTmp[i]);
    }
    Info << "check integer memset with offset" << endl; 
    delete inTmp, outTmp;
    
    // check scalarone memset

    // check general memset

    //delete ;
    pool->free(buf);
}

void checkMemSetScalarOne(label size,label offset)
{
    MemoryPool* pool = MemoryPool::getInstance();
    scalar* buf = static_cast<scalar*>(pool->allocate(size*sizeof(scalar)));

    scalar* inTmp = new scalar[size];
    scalar* outTmp = new scalar[size];
    scalar toll = 1.1*SMALL;
    std::fill_n(inTmp,size,1.0);
    pool->memSetScalarOne(buf);
    pool->copyOut(buf,outTmp);
    
    for (size_t i = 0; i < size; i++)
    {
        assert(abs(inTmp[i] - outTmp[i]) < toll);
    }
    Info << "check memSetScalarOne" << endl;
    // check memsetScalarOne with offset
    delete outTmp;
    outTmp = new scalar[size];
    pool->memSetScalarOne(
        buf,
        (size-offset)*sizeof(scalar),
        offset*sizeof(scalar)
    );
    pool->copyOut(buf,outTmp);
    
    for (size_t i = offset; i < size; i++)
    {
        assert(abs(inTmp[i] - outTmp[i]) < toll);
    }
    Info << "check memSetScalarOne with offset" << endl; 
    delete inTmp, outTmp;
    pool->free(buf);
}

void checkMemSet(label size,label offset)
{
    MemoryPool* pool = MemoryPool::getInstance();
    scalar* buf = static_cast<scalar*>(pool->allocate(size*sizeof(scalar)));

    scalar* inTmp = new scalar[size];
    scalar* outTmp = new scalar[size];
    scalar value = 1.0;
    scalar toll = 1.1*SMALL;
    std::fill_n(inTmp,size,value);
    pool->memSet(buf,&value,sizeof(scalar));
    pool->copyOut(buf,outTmp);
    
    for (size_t i = 0; i < size; i++)
    {
        assert(abs(inTmp[i] - outTmp[i]) < toll);
    }
    Info << "check memSet" << endl;
    // check memsetScalarOne with offset
    delete outTmp;
    outTmp = new scalar[size];
    pool->memSet(
        buf,
        &value,
        sizeof(value),
        (size-offset)*sizeof(scalar),
        offset*sizeof(scalar)
    );
    pool->copyOut(buf,outTmp);
    
    for (size_t i = offset; i < size; i++)
    {
        assert(abs(inTmp[i] - outTmp[i]) < toll);
    }
    Info << "check memSet with offset" << endl; 
    delete inTmp, outTmp;
    pool->free(buf);
}

void checkMemCopy(label size, label offset)
{
    MemoryPool* pool = MemoryPool::getInstance();
    
    scalar* scalarBuf = static_cast<scalar*>(pool->allocate(size*sizeof(scalar))); 
    scalar *copyBuf = static_cast<scalar*>(pool->allocate(size*sizeof(scalar))); 
    scalar* inTmp = new scalar[size];
    scalar* outTmp = new scalar[size];
    std::fill_n(inTmp, size, 0.0);
    pool->copyIn(scalarBuf,inTmp);
    
    pool->memCopy(copyBuf,scalarBuf);

    pool->copyOut(copyBuf, outTmp);
    for (size_t i = 0; i < size; i++)
    {
        assert(inTmp[i] == outTmp[i]);
    }
    Info << "check memcopy " << endl;

    //check memCopy with offset
    std::fill_n(inTmp, size, 1.0);
    pool->copyIn(scalarBuf,inTmp);
    
    pool->memCopy(
        copyBuf,                        //tgtptr
        scalarBuf,                      //srcptr
        (size-offset)*sizeof(scalar),   //nelements
        offset*sizeof(scalar),          //tgtoffset
        1*sizeof(scalar)                //srcoffset
    );

    pool->copyOut(copyBuf, outTmp);
    for (size_t i = offset; i < size; i++)
    {
        assert(inTmp[i-offset+1] == outTmp[i]);
    }
    Info << "check memcopy with offset" << endl;

    delete inTmp, outTmp;

    pool->free(scalarBuf);
    pool->free(copyBuf);
}

int main(int argc, char *argv[] )
{
    //argList::noBanner();
    //argList::noJobInfo();
    //argList::addArgument("dict", "The dictionary file to process");
    //argList args(argc,argv);
    
    //dictionary parsing
    fileName dictFileName = "memoryPoolDict";
    autoPtr<IFstream> dictFile(new IFstream(dictFileName));
    if (!dictFile().good())
    {
        FatalErrorInFunction
            << "Cannot open file " << dictFileName
            << exit(FatalError, 1);
    }


    dictionary dict(dictFile(), true);
    word poolType = dict.get<word>("type");
    auto poolProperties = dict.subDict(dict.get<word>("type"));
    label poolSize = poolProperties.get<label>("size");
    // ---------------------------------------//
    
    // declare helper pointers of array allocated with mem pool
    int* buf;
    scalar* scalarBuf;
    scalar* copyBuf;
    char* charBuf;
    // arraysize
    const label size = 40;
    // auxiliary buffers    

    // offset helper variables
    const label offset = 30;
    
    // construct memoryPool
    MemoryPool* pool
    (
        MemoryPool::New(dict)
    );

    assert(poolType == pool->type());
    Info << "check memory pool type" << endl;

    assert(pool->size() == poolSize);
    Info << "initial size equal to size in dictionary" << endl;

    MemoryPool* poolPtr_2 = pool->getInstance();
    assert(pool == poolPtr_2);
    Info << "check getInstance return the same instance" << endl;
 
    // check allocate function and arraySize functions
    charBuf = static_cast<char*>(pool->allocate(size));
    assert(pool->arraySizeInBytes(charBuf) == size);
    Info << "check allocated array size" << endl;

    Info << "pool size after array allocation : " << pool->size() << endl;
    pool->free(charBuf);
    Info << "pool size after array deallocation : " << pool->size() << endl;

    // check copyIn and copyOut function
    checkCopyInCopyOut(size,offset);

    // check memset function
    checkIntegerMemSet(size,offset);
    checkMemSetScalarOne(size,offset);
    checkMemSet(size,offset);

    // check memcopy
    checkMemCopy(size,offset);

    return 0;
}

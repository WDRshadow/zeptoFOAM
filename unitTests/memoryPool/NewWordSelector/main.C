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
    word poolType("dummyMemoryPool");
    label sizeInBytes = 1024ul* 1024 ; // 1MB
    MemoryPool* pool = MemoryPool::New(poolType,sizeInBytes);

    MemoryPool* poolPtr = MemoryPool::New(poolType,sizeInBytes);
    assert(poolPtr == pool);
    Info << " calling New return the same instance" << endl;


    return 0;
}

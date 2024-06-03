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

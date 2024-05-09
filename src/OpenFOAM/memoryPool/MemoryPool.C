#include "MemoryPool.H"
#ifdef have_umpire
    #include "umpireMemoryPool.H"
#endif
#include "fixedSizeMemoryPool.H"

/* Null, because instance will be initialized on demand. */
Foam::MemoryPool* Foam::MemoryPool::instance = 0;

Foam::MemoryPool* Foam::MemoryPool::getInstance(uint64_t estimatedNumBytes)
{
    if (instance == 0)
    {
        #ifdef have_umpire
        instance = new Foam::umpireMemoryPool(estimatedNumBytes);
        #else
        instance = new Foam::fixedSizeMemoryPool(estimatedNumBytes);
        #endif
    }
    return instance;
}

Foam::MemoryPool* Foam::MemoryPool::getInstance()
{
    return instance;
}

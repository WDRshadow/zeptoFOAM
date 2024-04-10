#ifndef memory_pools
#define memory_pools

#ifdef have_umpire
    #include "umpireMemoryPool.H"
    namespace Foam
    {
        typedef umpireMemoryPool memoryPool;
    }
#else
    #include "fixedSizeMemoryPool.H"
    namespace Foam
    {
        typedef fixedSizeMemoryPool memoryPool;
    }
#endif

#endif

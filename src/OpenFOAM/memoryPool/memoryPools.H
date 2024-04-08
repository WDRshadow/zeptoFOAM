
#include "umpireMemoryPool.H"
#include "fixedSizeMemoryPool.H"

#ifndef memory_pools
#define memory_pools

#ifdef have_umpire
    namespace Foam
    {
        typedef umpireMemoryPool memoryPool;
    }
#else
    namespace Foam
    {
        typedef fixedSizeMemoryPool memoryPool;
    }
#endif

#endif

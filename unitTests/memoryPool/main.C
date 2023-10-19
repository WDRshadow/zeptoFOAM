#include "cpuMemoryPool.H"
#ifdef have_cuda
#include "cudaMemoryPool.H"
#endif

using namespace Foam;

#ifdef have_cuda
    typedef cudaMemoryPool deviceMemoryPool;
#else
    typedef cpuMemoryPool deviceMemoryPool;
#endif

int main(int argc, char** argv)
{
    Info << "Creating device memory pool with 100 byres" << nl << nl;
    deviceMemoryPool* device_pool = deviceMemoryPool::getInstance(100);
    Info << "Allocated size: " << ((scalar) device_pool->allocatedSize()) << ", occupancy: " << ((scalar) device_pool->occupancy()) << endl << endl;

    Info << "Allocating 10-byte block" << nl << nl;
    char* ptr1 = device_pool->allocate<char>(10, nullptr);
    Info << "Allocated size: " << ((scalar) device_pool->allocatedSize()) << ", occupancy: " << ((scalar) device_pool->occupancy()) << endl << endl;

    Info << "Alocating 60-byte block" << nl << nl;
    char* ptr2 = device_pool->allocate<char>(60, nullptr);
    Info << "Allocated size: " << ((scalar) device_pool->allocatedSize()) << ", occupancy: " << ((scalar) device_pool->occupancy()) << endl << endl;

    Info << "Removing first 10-byte block" << nl << nl;
    device_pool->free<char>(ptr1);
    Info << "Allocated size: " << ((scalar) device_pool->allocatedSize()) << ", occupancy: " << ((scalar) device_pool->occupancy()) << endl << endl;

    Info << "Allocating 5-byte block" << nl << nl;
    char* ptr3 = device_pool->allocate<char>(5, nullptr);
    Info << "Allocated size: " << ((scalar) device_pool->allocatedSize()) << ", occupancy: " << ((scalar) device_pool->occupancy()) << endl << endl;

    return 0;
}

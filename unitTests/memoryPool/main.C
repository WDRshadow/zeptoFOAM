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
    bool showRelativeAddresses = true;

    Info << "Creating device memory pool with 100 byres" << nl;
    deviceMemoryPool* device_pool = deviceMemoryPool::getInstance(100);
    Info << "Allocated size: " << ((scalar) device_pool->allocatedSize()) << ", occupancy: " << ((scalar) device_pool->occupancy()) << endl;
    device_pool->showAllocated(showRelativeAddresses);
    device_pool->showUnallocated(showRelativeAddresses);
    Info << endl;

    Info << "Allocating 10-byte block" << nl;
    char* ptr1 = device_pool->allocate<char>(10, nullptr);
    Info << "Allocated size: " << ((scalar) device_pool->allocatedSize()) << ", occupancy: " << ((scalar) device_pool->occupancy()) << endl;
    device_pool->showAllocated(showRelativeAddresses);
    device_pool->showUnallocated(showRelativeAddresses);
    Info << endl;

    Info << "Alocating 60-byte block" << nl;
    char* ptr2 = device_pool->allocate<char>(60, nullptr);
    Info << "Allocated size: " << ((scalar) device_pool->allocatedSize()) << ", occupancy: " << ((scalar) device_pool->occupancy()) << endl;
    device_pool->showAllocated(showRelativeAddresses);
    device_pool->showUnallocated(showRelativeAddresses);
    Info << endl;

    Info << "Removing first 10-byte block" << nl;
    device_pool->free<char>(ptr1);
    Info << "Allocated size: " << ((scalar) device_pool->allocatedSize()) << ", occupancy: " << ((scalar) device_pool->occupancy()) << endl;
    device_pool->showAllocated(showRelativeAddresses);
    device_pool->showUnallocated(showRelativeAddresses);
    Info << endl;

    Info << "Allocating 5-byte block" << nl;
    char* ptr3 = device_pool->allocate<char>(5, nullptr);
    Info << "Allocated size: " << ((scalar) device_pool->allocatedSize()) << ", occupancy: " << ((scalar) device_pool->occupancy()) << endl;
    device_pool->showAllocated(showRelativeAddresses);
    device_pool->showUnallocated(showRelativeAddresses);
    Info << endl;

    Info << "Allocating 25-byte block" << nl;
    char* ptr4 = device_pool->allocate<char>(25, nullptr);
    Info << "Allocated size: " << ((scalar) device_pool->allocatedSize()) << ", occupancy: " << ((scalar) device_pool->occupancy()) << endl;
    device_pool->showAllocated(showRelativeAddresses);
    device_pool->showUnallocated(showRelativeAddresses);
    Info << endl;

    Info << "Allocating 5-byte block" << nl;
    char* ptr5 = device_pool->allocate<char>(5, nullptr);
    Info << "Allocated size: " << ((scalar) device_pool->allocatedSize()) << ", occupancy: " << ((scalar) device_pool->occupancy()) << endl;
    device_pool->showAllocated(showRelativeAddresses);
    device_pool->showUnallocated(showRelativeAddresses);
    Info << endl;
    Info << "Removing last 25-byte block" << nl;
    device_pool->free<char>(ptr4);
    Info << "Allocated size: " << ((scalar) device_pool->allocatedSize()) << ", occupancy: " << ((scalar) device_pool->occupancy()) << endl;
    device_pool->showAllocated(showRelativeAddresses);
    device_pool->showUnallocated(showRelativeAddresses);
    Info << endl;

    return 0;
}

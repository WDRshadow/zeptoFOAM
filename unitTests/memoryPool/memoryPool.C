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

    Info << "Test memory pool creation." << nl;
    Info << "Creating device memory pool with 100 byres" << nl;
    deviceMemoryPool* device_pool = deviceMemoryPool::getInstance(100);
    Info << "Allocated size: " << (static_cast<scalar>(device_pool->allocatedSize())) << ", occupancy: " << (static_cast<scalar>(device_pool->occupancy())) << endl;
    device_pool->showAllocated(showRelativeAddresses);
    device_pool->showUnallocated(showRelativeAddresses);
    Info << endl;

    Info << "Test block allocation." << nl;
    Info << "Allocating 10-byte block" << nl;
    char* ptr1 = device_pool->allocate<char>(10, nullptr);
    Info << "Allocated size: " << (static_cast<scalar>(device_pool->allocatedSize())) << ", occupancy: " << (static_cast<scalar>(device_pool->occupancy())) << endl;
    device_pool->showAllocated(showRelativeAddresses);
    device_pool->showUnallocated(showRelativeAddresses);
    Info << endl;

    Info << "Test multiple block allocation." << nl;
    Info << "Alocating 60-byte block" << nl;
    char* ptr2 = device_pool->allocate<char>(60, nullptr);
    Info << "Allocated size: " << (static_cast<scalar>(device_pool->allocatedSize())) << ", occupancy: " << (static_cast<scalar>(device_pool->occupancy())) << endl;
    device_pool->showAllocated(showRelativeAddresses);
    device_pool->showUnallocated(showRelativeAddresses);
    Info << endl;

    Info << "Test freeing a block." << nl;
    Info << "Removing first 10-byte block" << nl;
    device_pool->free<char>(ptr1);
    Info << "Allocated size: " << (static_cast<scalar>(device_pool->allocatedSize())) << ", occupancy: " << (static_cast<scalar>(device_pool->occupancy())) << endl;
    device_pool->showAllocated(showRelativeAddresses);
    device_pool->showUnallocated(showRelativeAddresses);
    Info << endl;

    Info << "Test allocation in freed space." << nl;
    Info << "Allocating 5-byte block" << nl;
    char* ptr3 = device_pool->allocate<char>(5, nullptr);
    Info << "Allocated size: " << (static_cast<scalar>(device_pool->allocatedSize())) << ", occupancy: " << (static_cast<scalar>(device_pool->occupancy())) << endl;
    device_pool->showAllocated(showRelativeAddresses);
    device_pool->showUnallocated(showRelativeAddresses);
    Info << endl;

    Info << "Test check on whether the block to allocate fits in empty blocks." << nl;
    Info << "Allocating 25-byte block" << nl;
    char* ptr4 = device_pool->allocate<char>(25, nullptr);
    Info << "Allocated size: " << (static_cast<scalar>(device_pool->allocatedSize())) << ", occupancy: " << (static_cast<scalar>(device_pool->occupancy())) << endl;
    device_pool->showAllocated(showRelativeAddresses);
    device_pool->showUnallocated(showRelativeAddresses);
    Info << endl;

    Info << "Test whether the creation of zero-size empty block is prevented." << nl;
    Info << "Allocating 5-byte block" << nl;
    char* ptr5 = device_pool->allocate<char>(5, nullptr);
    Info << "Allocated size: " << (static_cast<scalar>(device_pool->allocatedSize())) << ", occupancy: " << (static_cast<scalar>(device_pool->occupancy())) << endl;
    device_pool->showAllocated(showRelativeAddresses);
    device_pool->showUnallocated(showRelativeAddresses);
    Info << endl;

    Info << "Test whether contiguous empty blocks are merged (with following)." << nl;
    Info << "Removing last 25-byte block" << nl;
    device_pool->free<char>(ptr4);
    Info << "Allocated size: " << (static_cast<scalar>(device_pool->allocatedSize())) << ", occupancy: " << (static_cast<scalar>(device_pool->occupancy())) << endl;
    device_pool->showAllocated(showRelativeAddresses);
    device_pool->showUnallocated(showRelativeAddresses);
    Info << endl;

    Info << "Remove first block." << nl;
    Info << "Removing first 5-byte block" << nl;
    device_pool->free<char>(ptr3);
    Info << "Allocated size: " << (static_cast<scalar>(device_pool->allocatedSize())) << ", occupancy: " << (static_cast<scalar>(device_pool->occupancy())) << endl;
    device_pool->showAllocated(showRelativeAddresses);
    device_pool->showUnallocated(showRelativeAddresses);
    Info << endl;

    Info << "Test whether contiguous empty blocks are merged (with previous)." << nl;
    Info << "Removing 5-byte block" << nl;
    device_pool->free<char>(ptr5);
    Info << "Allocated size: " << (static_cast<scalar>(device_pool->allocatedSize())) << ", occupancy: " << (static_cast<scalar>(device_pool->occupancy())) << endl;
    device_pool->showAllocated(showRelativeAddresses);
    device_pool->showUnallocated(showRelativeAddresses);
    Info << endl;

    Info << "Test whether contiguous empty blocks are merged (both sides)." << nl;
    Info << "Removing 60-byte block" << nl;
    device_pool->free<char>(ptr2);
    Info << "Allocated size: " << (static_cast<scalar>(device_pool->allocatedSize())) << ", occupancy: " << (static_cast<scalar>(device_pool->occupancy())) << endl;
    device_pool->showAllocated(showRelativeAddresses);
    device_pool->showUnallocated(showRelativeAddresses);
    Info << endl;

    return 0;
}

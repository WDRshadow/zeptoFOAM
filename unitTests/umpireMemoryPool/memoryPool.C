#include "memoryPools.H"
#include <vector>
using namespace Foam;

template<typename T>
void print_values(T* ptr, int N)
{
     for (size_t i = 0; i < N; i++)
     {
          Info<< ptr[i]<<" ";
     }
     Info<<nl;
}

int main(int argc, char** argv)
{
    bool showRelativeAddresses = true;
    Info << "Test memory pool creation." << nl;
    Info << "Creating device memory pool with 100 bytes" << nl;
    memoryPool* device_pool = memoryPool::getInstance(100);
    Info << "Allocated size: " << (static_cast<scalar>(device_pool->allocatedSize()))
         << ", occupancy: " << (static_cast<scalar>(device_pool->occupancy())) << endl;
    device_pool->showAllocated(showRelativeAddresses);
    device_pool->showUnallocated(showRelativeAddresses);
    Info << endl;

    Info << "Test block allocation." << nl;
    Info << "Allocating 10-byte block" << nl;
    char* ptr1 = device_pool->allocate<char>(10, nullptr);
    device_pool->free(ptr1);

    //--- check pool member functions ---//
    Info<<nl<<"check public member function"<<nl;
    int N=10;
    const int n_ptr= 2;
    uint64 size = N * sizeof(int);
    std::vector<int*> vptr;
    for (size_t i = 0; i < n_ptr; i++)
    {
          vptr.push_back(device_pool->allocate<int>(N));
    }
    
    // sys pointer
    int* sys_ptr= new int[N];
    std::memset(sys_ptr,0,size);

    device_pool->memSet(vptr[0],1,N);

    device_pool->memCopy(vptr[1],vptr[0],N);

    device_pool->copyIn(vptr[0],sys_ptr,N);
    device_pool->copyOut(vptr[0],sys_ptr,N);
    print_values<int>(sys_ptr,N);
    
    device_pool->copyOut(vptr[1],sys_ptr,N);
    print_values<int>(sys_ptr,N);

    for (auto &&ptr : vptr)
    {
     device_pool->free(ptr);
    }
    delete [] sys_ptr;
    //---------------------//

    return 0;
}

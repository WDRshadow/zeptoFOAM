#include "memoryPools.H"
#include <umpire/Umpire.hpp>
#include <vector>
#include <typeinfo>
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

template<typename T>
void check_public_member_functions(const int N,const T& value)
{
    memoryPool* device_pool = memoryPool::getInstance();
    Info<<nl<<"check public member function for type: "<< typeid(value).name() <<nl;

    const int n_ptr= 2;
    uint64 size = N * sizeof(int);
    std::vector<T*> vptr;
    for (size_t i = 0; i < n_ptr; i++)
    {
          vptr.push_back(device_pool->allocate<T>(N));
    }
    
    // sys pointer
    T* sys_ptr= new T[N];
    std::memset(sys_ptr,0,size);
    device_pool->allocate(N,sys_ptr);
    device_pool->memSet(vptr[0],value,N);
    device_pool->copyOut(vptr[0],sys_ptr,N);
    print_values<T>(sys_ptr,N);

    device_pool->memCopy(vptr[1],vptr[0],N);

    device_pool->copyIn(vptr[1],sys_ptr,N);
    device_pool->copyOut(vptr[1],sys_ptr,N);
    print_values<T>(sys_ptr,N);
    for (auto &&ptr : vptr)
    {
     device_pool->free(ptr);
    }
    delete [] sys_ptr;
}

template<typename T>
void check_alllocate_copy(int N)
{
    memoryPool* device_pool = memoryPool::getInstance();

    Info<<nl<<"check allocate with copy for type: "<< typeid(T()).name() <<nl;

    T* ptr = new T[N];
    T* tmpPtr =(T* )device_pool->allocate(N,ptr);
    Info<<"allocation success"<<nl;
    device_pool->free(tmpPtr);
    Info<<"deallocation success"<<nl;

    delete [] ptr;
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

     //--- check allocate with copy ---//
     check_alllocate_copy<Foam::tensor>(10);

    //--- check pool member functions ---//

     int N = 1;

     Foam::scalar s(1.0);
     check_public_member_functions<Foam::scalar>(N,s);
     check_public_member_functions<Foam::label>(N,readLabel(" 10 "));
     
     Foam::tensor t(1,0,0,0,1,0,0,0,1); //identy tensor
     check_public_member_functions<Foam::tensor>(N,t);

     Foam::vector v(1.0,0.0,0.0);
     check_public_member_functions<Foam::vector>(N,v);
     
     Info<< "check access operator"<<nl;
     int* ptr2 = device_pool->allocate<int>(10,nullptr);
     
     for (size_t i = 0; i < 10; i++)
     {
          ptr2[i]=i;
          Info<< ptr2[i]<<" ";
     }
     
    //---------------------//

    return 0;
}

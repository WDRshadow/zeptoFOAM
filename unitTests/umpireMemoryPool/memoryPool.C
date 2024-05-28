/*---------------------------------------------------------------------------*\
-------------------------------------------------------------------------------
    Copyright (C) 2023-2024 CINECA
-------------------------------------------------------------------------------
License
    This file is part of zeptoFOAM.

    zeptoFOAM is free software: you can redistribute it and/or modify
    it under the terms of the GNU General Public License as published by
    the Free Software Foundation, either version 3 of the License, or
    (at your option) any later version.

    zeptoFOAM is distributed in the hope that it will be useful, but
    WITHOUT ANY WARRANTY; without even the implied warranty of MERCHANTABILITY
    or FITNESS FOR A PARTICULAR PURPOSE.  See the GNU General Public License
    for more details.

    You should have received a copy of the GNU General Public License
    along with zeptoFOAM.
    If not, see <http://www.gnu.org/licenses/>.

\*---------------------------------------------------------------------------*/

#include "MemoryPool.H"
#ifdef have_umpire
     #include <umpire/Umpire.hpp>
#endif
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
void check_public_member_functions(const int N,const T* value)
{
    MemoryPool* device_pool = MemoryPool::getInstance();
    Info<<nl<<"check public member function for type: "<< typeid(value).name() <<nl;

    const int n_ptr= 2;
    uint64_t size = N * sizeof(int);
    std::vector<T*> vptr;
    for (size_t i = 0; i < n_ptr; i++)
    {
          vptr.push_back((T*)device_pool->allocate(N*sizeof(T)));
    }

    // sys pointer
    T* sys_ptr= new T[N];
    std::memset(sys_ptr,0,size);
    //device_pool->allocate(N,sys_ptr);
    device_pool->allocate(N*sizeof(T),(void*)sys_ptr);
    //device_pool->memSet(vptr[0],value,N);
    device_pool->memSet((void*)vptr[0],(void*) value, sizeof(T));
    //device_pool->copyOut(vptr[0],sys_ptr,N);
    device_pool->copyOut((void*)vptr[0],(void*)sys_ptr,N*sizeof(T));
    print_values<T>(sys_ptr,N);

    //device_pool->memCopy(vptr[1],vptr[0],N);
    //device_pool->memCopy((void*)vptr[1],(void*)vptr[0],N*sizeof(T));

    //device_pool->copyIn(vptr[1],(void*)sys_ptr,N*sizeof(T));
    //device_pool->copyOut(vptr[1],(void*)sys_ptr,N*sizeof(T));
    //device_pool->copyOut(vptr[1],sys_ptr,N);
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
    MemoryPool* device_pool = MemoryPool::getInstance();

    Info<<nl<<"check allocate with copy for type: "<< typeid(T()).name() <<nl;

    T* ptr = new T[N];
    T* tmpPtr =(T* )device_pool->allocate(N*sizeof(T),ptr);
    Info<<"allocation success"<<nl;
    device_pool->free(tmpPtr);
    Info<<"deallocation success"<<nl;

    delete [] ptr;
}

int main(int argc, char** argv)
{
    bool showRelativeAddresses = true;
    size_t initialSize = 1024ul * 1024;
    Info << "Test memory pool creation." << nl;
    Info << "Creating device memory pool with " <<  initialSize <<" bytes" << nl;
    MemoryPool* device_pool = MemoryPool::getInstance(initialSize);
    Info << "Allocated size: " << (static_cast<scalar>(device_pool->allocatedSize()))
         << ", occupancy: " << (static_cast<scalar>(device_pool->occupancy())) << endl;
    //device_pool->showAllocated(showRelativeAddresses);
    //device_pool->showUnallocated(showRelativeAddresses);
    Info << endl;

    Info << "Test block allocation." << nl;
    Info << "Allocating 10-byte block" << nl;
    char* ptr1 =(char*)device_pool->allocate(10*sizeof(char), nullptr);
        Info << "Allocated size: " << (static_cast<scalar>(device_pool->allocatedSize()))
         << ", occupancy: " << (static_cast<scalar>(device_pool->occupancy())) << endl;
    device_pool->free(ptr1);

     //--- check allocate with copy ---//
     check_alllocate_copy<Foam::tensor>(10);

    //--- check pool member functions ---//

     int N = 2;

     Foam::scalar s(1.0);
     check_public_member_functions<Foam::scalar>(N,&s);
     auto str = readLabel(" 10 ");
     check_public_member_functions<Foam::label>(N,&str);

     Foam::tensor t(1,0,0,0,1,0,0,0,1); //identy tensor
     check_public_member_functions<Foam::tensor>(N,&t);

     Foam::vector v(0.0,1.0,0.0);
     check_public_member_functions<Foam::vector>(N,&v);

#if (have_cuda && have_managed) || !have_cuda
     Info<< "check access operator"<<nl;
     int* ptr2 =(int*)device_pool->allocate(10*sizeof(int),nullptr);

     for (size_t i = 0; i < 10; i++)
     {
          ptr2[i]=i;
          Info<< ptr2[i]<<" ";
     }
#endif
    //---------------------//

    return EXIT_SUCCESS;
}

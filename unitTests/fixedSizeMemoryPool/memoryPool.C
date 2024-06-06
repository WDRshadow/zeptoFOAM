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

#include "fixedSizeMemoryPool.H"

using namespace Foam;


int main(int argc, char** argv)
{
    bool showRelativeAddresses = true;

    Info << "Test memory pool creation." << nl;
    Info << "Creating device memory pool with 100 byres" << nl;
    MemoryPool* device_pool = fixedSizeMemoryPool::getInstance(100);
    Info << "Allocated size: " << (static_cast<scalar>(device_pool->allocatedSize()))
         << ", occupancy: " << (static_cast<scalar>(device_pool->occupancy())) << endl;
    device_pool->showAllocated(showRelativeAddresses);
    device_pool->showUnallocated(showRelativeAddresses);
    Info << endl;

    Info << "Test block allocation." << nl;
    Info << "Allocating 10-byte block" << nl;
    char* ptr1 = device_pool->allocate<char>(10, nullptr);
    Info << "Allocated size: " << (static_cast<scalar>(device_pool->allocatedSize()))
         << ", occupancy: " << (static_cast<scalar>(device_pool->occupancy())) << endl;
    device_pool->showAllocated(showRelativeAddresses);
    device_pool->showUnallocated(showRelativeAddresses);
    Info << endl;

    Info << "Test multiple block allocation." << nl;
    Info << "Alocating 60-byte block" << nl;
    char* ptr2 = device_pool->allocate<char>(60, nullptr);
    Info << "Allocated size: " << (static_cast<scalar>(device_pool->allocatedSize()))
         << ", occupancy: " << (static_cast<scalar>(device_pool->occupancy())) << endl;
    device_pool->showAllocated(showRelativeAddresses);
    device_pool->showUnallocated(showRelativeAddresses);
    Info << endl;

    Info << "Test freeing a block." << nl;
    Info << "Removing first 10-byte block" << nl;
    device_pool->free<char>(ptr1);
    Info << "Allocated size: " << (static_cast<scalar>(device_pool->allocatedSize()))
         << ", occupancy: " << (static_cast<scalar>(device_pool->occupancy())) << endl;
    device_pool->showAllocated(showRelativeAddresses);
    device_pool->showUnallocated(showRelativeAddresses);
    Info << endl;

    Info << "Test allocation in freed space." << nl;
    Info << "Allocating 5-byte block" << nl;
    char* ptr3 = device_pool->allocate<char>(5, nullptr);
    Info << "Allocated size: " << (static_cast<scalar>(device_pool->allocatedSize()))
         << ", occupancy: " << (static_cast<scalar>(device_pool->occupancy())) << endl;
    device_pool->showAllocated(showRelativeAddresses);
    device_pool->showUnallocated(showRelativeAddresses);
    Info << endl;

    Info << "Test check on whether the block to allocate fits in empty blocks." << nl;
    Info << "Allocating 25-byte block" << nl;
    char* ptr4 = device_pool->allocate<char>(25, nullptr);
    Info << "Allocated size: " << (static_cast<scalar>(device_pool->allocatedSize()))
         << ", occupancy: " << (static_cast<scalar>(device_pool->occupancy())) << endl;
    device_pool->showAllocated(showRelativeAddresses);
    device_pool->showUnallocated(showRelativeAddresses);

    Info << endl;
    Info << "Test whether the creation of zero-size empty block is prevented." << nl;
    Info << "Allocating 5-byte block" << nl;
    char* ptr5 = device_pool->allocate<char>(5, nullptr);
    Info << "Allocated size: " << (static_cast<scalar>(device_pool->allocatedSize()))
         << ", occupancy: " << (static_cast<scalar>(device_pool->occupancy())) << endl;
    device_pool->showAllocated(showRelativeAddresses);
    device_pool->showUnallocated(showRelativeAddresses);
    Info << endl;

    Info << "Test whether contiguous empty blocks are merged (with following)." << nl;
    Info << "Removing last 25-byte block" << nl;
    device_pool->free<char>(ptr4);
    Info << "Allocated size: " << (static_cast<scalar>(device_pool->allocatedSize()))
         << ", occupancy: " << (static_cast<scalar>(device_pool->occupancy())) << endl;
    device_pool->showAllocated(showRelativeAddresses);
    device_pool->showUnallocated(showRelativeAddresses);
    Info << endl;

    Info << "Remove first block." << nl;
    Info << "Removing first 5-byte block" << nl;
    device_pool->free<char>(ptr3);
    Info << "Allocated size: " << (static_cast<scalar>(device_pool->allocatedSize()))
         << ", occupancy: " << (static_cast<scalar>(device_pool->occupancy())) << endl;
    device_pool->showAllocated(showRelativeAddresses);
    device_pool->showUnallocated(showRelativeAddresses);
    Info << endl;

    Info << "Test whether contiguous empty blocks are merged (with previous)." << nl;
    Info << "Removing 5-byte block" << nl;
    device_pool->free<char>(ptr5);
    Info << "Allocated size: " << (static_cast<scalar>(device_pool->allocatedSize()))
         << ", occupancy: " << (static_cast<scalar>(device_pool->occupancy())) << endl;
    device_pool->showAllocated(showRelativeAddresses);
    device_pool->showUnallocated(showRelativeAddresses);
    Info << endl;

    Info << "Test whether contiguous empty blocks are merged (both sides)." << nl;
    Info << "Removing 60-byte block" << nl;
    device_pool->free<char>(ptr2);
    Info << "Allocated size: " << (static_cast<scalar>(device_pool->allocatedSize()))
         << ", occupancy: " << (static_cast<scalar>(device_pool->occupancy())) << endl;
    device_pool->showAllocated(showRelativeAddresses);
    device_pool->showUnallocated(showRelativeAddresses);
    Info << endl;

    return 0;
}

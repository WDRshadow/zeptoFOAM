/*---------------------------------------------------------------------------*\
  =========                 |
  \\      /  F ield         | OpenFOAM: The Open Source CFD Toolbox
   \\    /   O peration     |
    \\  /    A nd           | www.openfoam.com
     \\/     M anipulation  |
-------------------------------------------------------------------------------
    Copyright (C) 2011-2016 OpenFOAM Foundation
    Copyright (C) 2017-2022 OpenCFD Ltd.
    Copyright (C) 2022-2023 Cineca
-------------------------------------------------------------------------------
License
    This file is part of OpenFOAM.

    OpenFOAM is free software: you can redistribute it and/or modify it
    under the terms of the GNU General Public License as published by
    the Free Software Foundation, either version 3 of the License, or
    (at your option) any later version.

    OpenFOAM is distributed in the hope that it will be useful, but WITHOUT
    ANY WARRANTY; without even the implied warranty of MERCHANTABILITY or
    FITNESS FOR A PARTICULAR PURPOSE.  See the GNU General Public License
    for more details.

    You should have received a copy of the GNU General Public License
    along with OpenFOAM.  If not, see <http://www.gnu.org/licenses/>.

\*---------------------------------------------------------------------------*/

#ifndef zeptoFoamInit_H
#define zeptoFoamInit_H

#include "cpuMemoryPool.H"
#ifdef have_cuda
    #include "cudaMemoryPool.H"
    typedef cudaMemoryPool deviceMemoryPool;
    // template <class T> using deviceField = cudaField<T>;
    #define deviceField cudaField
#else
    typedef cpuMemoryPool deviceMemoryPool;
    // template <class T> using deviceField = cpuField<T>;
    #define deviceField cpuField
#endif

class zeptoFoamInit
{
    private:
        deviceMemoryPool* device_pool_;

    public:

        // Constructor
        zeptoFoamInit(uint64 bytesRequired)
        {
            device_pool_ = deviceMemoryPool::getInstance(bytesRequired);
        }

        // Destructor
        ~zeptoFoamInit()
        {
            delete device_pool_;
        }

        // Returns memory pool
        deviceMemoryPool* device_pool()
        {
            return device_pool_;
        }
};

#endif

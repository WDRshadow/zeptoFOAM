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

#include "fixedSizeMemoryPool.H"

class zeptoFoamInit
{
    private:
        fixedSizeMemoryPool* device_pool_;

    public:

        // Constructor
        zeptoFoamInit(uint64 bytesRequired)
        {
            #ifdef have_cuda
                label devID;
                label nDevs;
                cudaGetDeviceCount(&nDevs);
                devID = Pstream::myProcNo() % nDevs;
                cudaSetDevice(devID);
                // label test;
                // cudaGetDevice(&test);
                // Pout << "-> Bound to device " << test << nl;
            #endif
            device_pool_ = fixedSizeMemoryPool::getInstance(bytesRequired);
        }

        // Destructor
        ~zeptoFoamInit()
        {
            delete device_pool_;
        }

        // Returns memory pool
        fixedSizeMemoryPool* device_pool()
        {
            return device_pool_;
        }
};

#endif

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

#ifndef zeptoFoamInit_H
#define zeptoFoamInit_H

#include "MemoryPool.H"
#include "deviceInit.H"

class zeptoFoamInit
{
    private:
        MemoryPool* pool_;
        deviceInit* init_;

    public:

        // Constructor
        zeptoFoamInit
        (
            const uint64_t bytesRequired,
            const word& type = "fixedSizeMemoryPool"
        )
        {
            init_ = deviceInit::New();
            pool_ = MemoryPool::New(type, bytesRequired);
        }

        // Destructor
        ~zeptoFoamInit()
        {
            if (pool_)
                delete pool_;

            if (init_)
                delete init_;
        }

        // Returns memory pool
        MemoryPool* device_pool()
        {
            return pool_;
        }
};

#endif

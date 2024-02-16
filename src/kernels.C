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

#include "kernels.H"
#ifdef have_cuda
#include "global.cuh"
#else
#include <cstdio>
#endif

void deviceSynchronize()
{
#ifdef have_cuda
    cudaDeviceSynchronize();
#endif
    return;
}

void devicePrint(const int* value){
#ifdef have_cuda
    cudaKernels::printDeviceInteger(value, 1);
#else
    printf("%d", *value);
#endif
    return;
}

void devicePrint(const double* value){
#ifdef have_cuda
    cudaKernels::printDeviceDouble(value, 1);
#else
    printf("%23.16e", *value);
#endif
    return;
}


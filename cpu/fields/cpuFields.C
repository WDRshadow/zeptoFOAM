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


#ifndef have_cuda
// ************************************************************************* //

#include "cpuFields.H"
#include <cstdio>

// * * * * * * * * * * * * * * * * CPU Kernels  * * * * * * * * * * * * * * * //

template<int nComps>
double cpuKernels::cpuDot
(
    const int size,
    const double* fldX,
    const double* fldY
)
{
    double result = 0;
    for (int iCell = 0; iCell < size; ++iCell)
    {
        for (int iComp = 0; iComp < nComps; ++iComp)
        {
            result +=  fldX[iCell*nComps + iComp]
                   *  fldY[iCell*nComps + iComp];
        }
    }
    return result;
}

template<int nComps>
void cpuKernels::cpuComponent
(
    const int direction,
    const int size,
    const double* src,
    double* dest
)
{
    for (int iCell = 0; iCell < size; ++iCell)
    {
        dest[iCell] = src[nComps*iCell+direction];
    }
    return;
}

// * * * * * * * * * * * *  Explicit instantiations * * * * * * * * * * * *  //

template double cpuKernels::cpuDot<1>
(
    const int size,
    const double* fldX,
    const double* fldY
);

template double cpuKernels::cpuDot<3>
(
    const int size,
    const double* fldX,
    const double* fldY
);

template void cpuKernels::cpuComponent<1>
(
    const int direction,
    const int size,
    const double* src,
    double* dest
);

template void cpuKernels::cpuComponent<3>
(
    const int direction,
    const int size,
    const double* src,
    double* dest
);

// ************************************************************************* //
#endif

// ************************************************************************* //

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
#include <cmath>

// * * * * * * * * * * * * * * * * CPU Kernels  * * * * * * * * * * * * * * * //

template<int nComps>
double cpuKernels::dot
(
    const int            size,
    const double * const fldX,
    const double * const fldY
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
void cpuKernels::axpy
(
    const int            size,
    const double         alpha,
    const double * const fldX,
          double * const fldY
)
{
    for (int iCell = 0; iCell < nComps*size; ++iCell)
    {
        fldY[iCell] += alpha * fldX[iCell];
    }
    return;
}

template<int nComps>
void cpuKernels::aypx
(
    const int            size,
    const double         beta,
    const double * const fldX,
          double * const fldY
)
{
    for (int iCell = 0; iCell < nComps*size; ++iCell)
    {
        fldY[iCell] *= beta;
        fldY[iCell] += fldX[iCell];
    }
    return;
}

template<int nComps>
void cpuKernels::component
(
    const int            direction,
    const int            size,
    const double * const src,
          double * const dest
)
{
    for (int iCell = 0; iCell < size; ++iCell)
    {
        dest[iCell] = src[nComps*iCell+direction];
    }
    return;
}

template<int nComps>
double cpuKernels::normL1
(
    const int            size,
    const double * const fld
)
{
    double result = 0;
    for (int iCell = 0; iCell < size; ++iCell)
    {
        for (int iComp = 0; iComp < nComps; ++iComp)
        {
            result +=  std::abs(fld[iCell*nComps + iComp]);
        }
    }
    return result;
}

template<int nComps>
void cpuKernels::average
(
    const int            size,
    const double * const fld,
          double * const result
)
{
    double nMinusOne = 1.0 / ((double) size);
    for (int iCell = 0; iCell < size; ++iCell)
    {
        for (int iComp = 0; iComp < nComps; ++iComp)
        {
            result[iComp] += fld[iCell*nComps + iComp];
        }
    }
    for (int iComp = 0; iComp < nComps; ++iComp)
    {
        result[iComp] *= nMinusOne;
    }
    return;
}

// * * * * * * * * * * * *  Explicit instantiations * * * * * * * * * * * *  //

template double cpuKernels::dot<1>
(
    const int            size,
    const double * const fldX,
    const double * const fldY
);

template double cpuKernels::dot<3>
(
    const int            size,
    const double * const fldX,
    const double * const fldY
);

template void cpuKernels::axpy<1>
(
    const int            size,
    const double         alpha,
    const double * const fldX,
          double * const fldY
);

template void cpuKernels::axpy<3>
(
    const int            size,
    const double         alpha,
    const double * const fldX,
          double * const fldY
);

template void cpuKernels::aypx<1>
(
    const int            size,
    const double         beta,
    const double * const fldX,
          double * const fldY
);

template void cpuKernels::aypx<3>
(
    const int            size,
    const double         beta,
    const double * const fldX,
          double * const fldY
);

template void cpuKernels::component<1>
(
    const int            direction,
    const int            size,
    const double * const src,
          double * const dest
);

template void cpuKernels::component<3>
(
    const int            direction,
    const int            size,
    const double * const src,
          double * const dest
);

template double cpuKernels::normL1<1>
(
    const int            size,
    const double * const fld
);

template double cpuKernels::normL1<3>
(
    const int            size,
    const double * const fld
);

template void cpuKernels::average<1>
(
    const int            size,
    const double * const fld,
            double * const result
);

template void cpuKernels::average<3>
(
    const int            size,
    const double * const fld,
          double * const result
);

// ************************************************************************* //
#endif

// ************************************************************************* //

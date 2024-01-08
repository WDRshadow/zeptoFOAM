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
double cpuKernels::computeDot
(
    const int            size,
    const double * const fldX,
    const double * const fldY
)
{
    double result = 0;
    for (int celli = 0; celli < size; ++celli)
    {
        for (int cmpt = 0; cmpt < nComps; ++cmpt)
        {
            result += fldX[celli*nComps + cmpt]
                    * fldY[celli*nComps + cmpt];
        }
    }
    return result;
}

template<int nComps>
void cpuKernels::computeAxpy
(
    const int            size,
    const double         alpha,
    const double * const fldX,
          double * const fldY
)
{
    for (int celli = 0; celli < nComps*size; ++celli)
    {
        fldY[celli] += alpha*fldX[celli];
    }
    return;
}

template<int nComps>
void cpuKernels::computeAypx
(
    const int            size,
    const double         beta,
    const double * const fldX,
          double * const fldY
)
{
    for (int celli = 0; celli < nComps*size; ++celli)
    {
        fldY[celli] *= beta;
        fldY[celli] += fldX[celli];
    }
    return;
}

template<int nComps>
void cpuKernels::extractComponent
(
    const int            direction,
    const int            size,
    const double * const src,
          double * const dest
)
{
    for (int celli = 0; celli < size; ++celli)
    {
        dest[celli] = src[nComps*celli + direction];
    }
    return;
}

template<int nComps>
void cpuKernels::replaceComponent
(
    const int            direction,
    const int            size,
    const double * const src,
          double * const dest
)
{
    for (int celli = 0; celli < size; ++celli)
    {
        dest[nComps*celli + direction] = src[celli];
    }
    return;
}

template<int nComps>
double cpuKernels::computeNormL1
(
    const int            size,
    const double * const fld
)
{
    double result = 0;
    for (int celli = 0; celli < size; ++celli)
    {
        for (int cmpt = 0; cmpt < nComps; ++cmpt)
        {
            result += std::abs(fld[celli*nComps + cmpt]);
        }
    }
    return result;
}

template<int nComps>
void cpuKernels::computeAverage
(
    const int            size,
    const double * const fld,
          double * const result
)
{
    double nMinusOne = 1.0 / (static_cast<double>(size));
    for (int celli = 0; celli < size; ++celli)
    {
        for (int cmpt = 0; cmpt < nComps; ++cmpt)
        {
            result[cmpt] += fld[celli*nComps + cmpt];
        }
    }
    for (int cmpt = 0; cmpt < nComps; ++cmpt)
    {
        result[cmpt] *= nMinusOne;
    }
    return;
}

template<int nComps>
void cpuKernels::computeReciprocal
(
    const int            size,
    const double * const fld,
          double * const result
)
{
    for (int celli = 0; celli < nComps*size; ++celli)
    {
        result[celli] = 1.0 / fld[celli];
    }
    return;
}

template<int nComps>
void cpuKernels::computeUnarySumField
(
    const int            size,
    const double * const fld,
          double * const result
)
{
    for (int celli = 0; celli < nComps*size; ++celli)
    {
        result[celli] += fld[celli];
    }
    return;
}

template<int nComps>
void cpuKernels::computeUnarySubtractionField
(
    const int            size,
    const double * const fld,
          double * const result
)
{
    for (int celli = 0; celli < nComps*size; ++celli)
    {
        result[celli] -= fld[celli];
    }
    return;
}

template<int nComps>
void cpuKernels::computeUnaryProductField
(
    const int            size,
    const double * const fld,
          double * const result
)
{
    for (int celli = 0; celli < nComps*size; ++celli)
    {
        result[celli] *= fld[celli];
    }
    return;
}

template<int nComps>
void cpuKernels::computeUnaryDivisionField
(
    const int            size,
    const double * const fld,
          double * const result
)
{
    for (int celli = 0; celli < size; ++celli)
    {
        for (int cmpt = 0; cmpt < nComps; ++ cmpt)
        {
            result[nComps*celli + cmpt] /= fld[celli];
        }
    }
    return;
}

template<int nComps>
void cpuKernels::computeOffset
(
    const int            size,
    const double * const offset,
          double * const result
)
{
    for (int celli = 0; celli < size; ++celli)
    {
        for (int cmpt = 0; cmpt < nComps; ++cmpt)
        {
            result[cmpt + nComps*celli] += offset[cmpt];
        }
    }
    return;
}

template<int nComps>
void cpuKernels::computeScaling
(
    const int            size,
    const double         scalingFactor,
          double * const result
)
{
    for (int celli = 0; celli < nComps*size; ++celli)
    {
        result[celli] *= scalingFactor;
    }
    return;
}

// * * * * * * * * * * * *  Explicit instantiations * * * * * * * * * * * *  //

template double cpuKernels::computeDot<1>
(
    const int            size,
    const double * const fldX,
    const double * const fldY
);

template double cpuKernels::computeDot<3>
(
    const int            size,
    const double * const fldX,
    const double * const fldY
);

template void cpuKernels::computeAxpy<1>
(
    const int            size,
    const double         alpha,
    const double * const fldX,
          double * const fldY
);

template void cpuKernels::computeAxpy<3>
(
    const int            size,
    const double         alpha,
    const double * const fldX,
          double * const fldY
);

template void cpuKernels::computeAypx<1>
(
    const int            size,
    const double         beta,
    const double * const fldX,
          double * const fldY
);

template void cpuKernels::computeAypx<3>
(
    const int            size,
    const double         beta,
    const double * const fldX,
          double * const fldY
);

template void cpuKernels::extractComponent<1>
(
    const int            direction,
    const int            size,
    const double * const src,
          double * const dest
);

template void cpuKernels::extractComponent<3>
(
    const int            direction,
    const int            size,
    const double * const src,
          double * const dest
);

template void cpuKernels::replaceComponent<1>
(
    const int            direction,
    const int            size,
    const double * const src,
          double * const dest
);

template void cpuKernels::replaceComponent<3>
(
    const int            direction,
    const int            size,
    const double * const src,
          double * const dest
);

template double cpuKernels::computeNormL1<1>
(
    const int            size,
    const double * const fld
);

template double cpuKernels::computeNormL1<3>
(
    const int            size,
    const double * const fld
);

template void cpuKernels::computeAverage<1>
(
    const int            size,
    const double * const fld,
          double * const result
);

template void cpuKernels::computeAverage<3>
(
    const int            size,
    const double * const fld,
          double * const result
);

template void cpuKernels::computeReciprocal<1>
(
    const int            size,
    const double * const fld,
          double * const result
);

template void cpuKernels::computeReciprocal<3>
(
    const int            size,
    const double * const fld,
          double * const result
);

template void cpuKernels::computeUnarySumField<1>
(
    const int            size,
    const double * const fld,
          double * const result
);

template void cpuKernels::computeUnarySumField<3>
(
    const int            size,
    const double * const fld,
          double * const result
);

template void cpuKernels::computeUnarySubtractionField<1>
(
    const int            size,
    const double * const fld,
          double * const result
);

template void cpuKernels::computeUnarySubtractionField<3>
(
    const int            size,
    const double * const fld,
          double * const result
);

template void cpuKernels::computeUnaryProductField<1>
(
    const int            size,
    const double * const fld,
          double * const result
);

template void cpuKernels::computeUnaryProductField<3>
(
    const int            size,
    const double * const fld,
          double * const result
);

template void cpuKernels::computeUnaryDivisionField<1>
(
    const int            size,
    const double * const fld,
          double * const result
);

template void cpuKernels::computeUnaryDivisionField<3>
(
    const int            size,
    const double * const fld,
          double * const result
);

template void cpuKernels::computeOffset<1>
(
    const int            size,
    const double * const offset,
            double * const result
);

template void cpuKernels::computeOffset<3>
(
    const int            size,
    const double * const offset,
            double * const result
);

template void cpuKernels::computeScaling<1>
(
    const int            size,
    const double         scalingFactor,
          double * const result
);

template void cpuKernels::computeScaling<3>
(
    const int            size,
    const double         scalingFactor,
          double * const result
);

// ************************************************************************* //
#endif

// ************************************************************************* //

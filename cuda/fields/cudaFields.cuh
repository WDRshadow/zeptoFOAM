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

#ifdef have_cuda
// ************************************************************************* //

#include "global.cuh"

namespace cudaKernels
{
    template<int nComps>
    void computeDot
    (
        const int            size,
        const double * const fldX,
        const double * const fldY,
              double * const result
    );

    template<int nComps>
    void computeAxpy
    (
        const int            size,
        const double         alpha,
        const double * const fldX,
              double * const fldY
    );

    template<int nComps>
    void computeAypx
    (
        const int            size,
        const double         beta,
        const double * const fldX,
              double * const fldY
    );

    template<int nComps>
    void extractComponent
    (
        const int            direction,
        const int            size,
        const double * const src,
              double * const dest
    );

    template<int nComps>
    void replaceComponent
    (
        const int            direction,
        const int            size,
        const double * const src,
              double * const dest
    );

    template<int nComps>
    void computeNormL1
    (
        const int            size,
        const double * const fld,
              double * const result
    );

    template<int nComps>
    void computeAverage
    (
        const int            size,
        const double * const fld,
              double * const result
    );

    template<int nComps>
    void computeReciprocal
    (
        const int            size,
        const double * const fld,
              double * const result
    );

    template<int nComps>
    void computeUnarySumField
    (
        const int            size,
        const double * const fld,
              double * const result
    );

    template<int nComps>
    void computeUnaryProductField
    (
        const int            size,
        const double * const fld,
              double * const result
    );

    template<int nComps>
    void computeUnaryDivisionField
    (
        const int            size,
        const double * const fld,
              double * const result
    );

    template<int nComps>
    void computeUnarySubtractionField
    (
        const int            size,
        const double * const fld,
              double * const result
    );

    template<int nComps>
    void computeOffset
    (
        const int            size,
        const double * const offset,
              double * const result
    );

    template<int nComps>
    void computeScaling
    (
        const int            size,
        const double         scalingFactor,
              double * const result
    );

}

// ************************************************************************* //
#endif

// ************************************************************************* //

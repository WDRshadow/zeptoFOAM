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

#include "cpulduMatrix.H"
#include <cmath>

// * * * * * * * * * * * * * * * * CPU Kernels  * * * * * * * * * * * * * * //

void cpuKernels::computeAmul
(
    const int nCells,
    const int nInternalFaces,
    const int * const owner,
    const int * const neighbour,
    const double * const diag,
    const double * const upper,
    const double * const lower,
    const double * const psi,
    double * const Apsi
)
{
    for (int celli = 0; celli < nCells; ++celli)
    {
        Apsi[celli] = diag[celli]*psi[celli];
    }

    for (int facei = 0; facei < nInternalFaces; ++facei)
    {
        int own = owner[facei];
        int nei = neighbour[facei];
        Apsi[own] += upper[facei]*psi[nei];
        Apsi[nei] += lower[facei]*psi[own];
    }

    return;
}

void cpuKernels::computeSumA
(
    const int nCells,
    const int nInternalFaces,
    const int * const owner,
    const int * const neighbour,
    const double * const diag,
    const double * const upper,
    const double * const lower,
    double * const sumA
)
{
    for (int celli = 0; celli < nCells; ++celli)
    {
        sumA[celli] = diag[celli];
    }

    for (int facei = 0; facei < nInternalFaces; ++facei)
    {
        int own = owner[facei];
        int nei = neighbour[facei];
        sumA[own] += upper[facei];
        sumA[nei] += lower[facei];
    }

    return;
}


void cpuKernels::computeNormFactor
(
    const int size,
    const double * const Apsi,
    const double * const avgPsiSumA,
    const double * const source,
    double * const normFactor
)
{
    for (int celli = 0; celli < size; ++celli)
    {
        *normFactor += std::abs(Apsi[celli]   - avgPsiSumA[celli]);
        *normFactor += std::abs(source[celli] - avgPsiSumA[celli]);
    }

    return;
}

void cpuKernels::addToInternalField
(
    const int beginFace,
    const int endFace,
    const int * const owners,
    const double * const internalCoeffs,
          double * const diag
)
{
    for(int facei=beginFace; facei<endFace; ++facei)
    {
        // Extract indices
        int own = owners[facei];
        int iLocFace = facei - beginFace;

        diag[own] += internalCoeffs[iLocFace];
    }
}

// ************************************************************************* //
#endif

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
    for (int iCell = 0; iCell < nCells; ++iCell)
    {
        Apsi[iCell] = diag[iCell]*psi[iCell];
    }

    for (int iFace = 0; iFace < nInternalFaces; ++iFace)
    {
        int iOwner = owner[iFace];
        int iNeigh = neighbour[iFace];
        Apsi[iOwner] += upper[iFace]*psi[iOwner];
        Apsi[iNeigh] += lower[iFace]*psi[iNeigh];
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
    for (int iCell = 0; iCell < nCells; ++iCell)
    {
        sumA[iCell] = diag[iCell];
    }

    for (int iFace = 0; iFace < nInternalFaces; ++iFace)
    {
        int iOwner = owner[iFace];
        int iNeigh = neighbour[iFace];
        sumA[iOwner] += upper[iFace];
        sumA[iNeigh] += lower[iFace];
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
    for (int iCell = 0; iCell < size; ++iCell)
    {
        *normFactor += std::abs(Apsi[iCell]   - avgPsiSumA[iCell]);
        *normFactor += std::abs(source[iCell] - avgPsiSumA[iCell]);
    }

    return;
}

// ************************************************************************* //
// Explicit instantation


// ************************************************************************* //
#endif

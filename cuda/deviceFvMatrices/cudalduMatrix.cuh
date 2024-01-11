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

namespace cudaKernels
{

void computeAmul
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
);

void computeSumA
(
    const int nCells,
    const int nInternalFaces,
    const int * const owner,
    const int * const neighbour,
    const double * const diag,
    const double * const upper,
    const double * const lower,
    double * const sumA
);


void computeNormFactor
(
    const int size,
    const double * const Apsi,
    const double * const avgPsiSumA,
    const double * const source,
    double * const normFactor
);

void addToInternalField
(
    const int beginFace,
    const int endFace,
    const int * const owners,
    const double * const internalCoeffs,
          double * const diag
);

}

// ************************************************************************* //
#endif

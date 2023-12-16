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

namespace cpuKernels
{

template <int nComps>
void interpolateVolumeToSurfaceInternal
(
    const int            nInternalFaces,
    const int *    const owners,
    const int *    const neighs,
    const double * const cellValuesSource,
    const double * const weights,
          double * const faceValuesTarget
);

template <int nComps>
void interpolateVolumeToSurfaceBoundary
(
    const int            beginFace,
    const int            endFace,
    const int *    const owners,
    const double * const cellValuesSource,
          double * const faceValuesTarget
);

template <int nComps>
void computeDotInterpolateInternal
(
    const int            nInternalFaces,
    const int *    const owner,
    const int *    const neighbour,
    const double * const Sf,
    const double * const vf,
    const double * const weights,
          double * const sf
);

template <int nComps>
void computeDotInterpolateBoundary
(
    const int            beginFace,
    const int            endFace,   
    const double * const Sf,
    const double * const vf,
          double * const sf
);

void computeWeightsInternal
(
    const int            nInternalFaces,
    const int    * const owner,
    const int    * const neighbour,
    const double * const C,
    const double * const Cf,
    const double * const Sf,
          double * const w
);

void computeDeltaCoeffsInternal
(
    const int            nInternalFaces,
    const double * const ccDists,
          double * const deltaCoeffs
);

void computeDeltaCoeffsBoundary
(
    const int            beginFace,
    const int            endFace,
    const double * const cfDists,
          double * const deltaCoeffs
);

void computeNonOrthoDeltaCoeffsInternal
(
    const int            nInternalFaces,
    const int * const owners,
    const int * const neighs,
    const double * const C,
    const double * const Sf,
    const double * const magSf,
          double * const nonOrthoDeltaCoeffs
);

void computeNonOrthoDeltaCoeffsBoundary
(
    const int            beginFace,
    const int            endFace,
    const int * const owners,
    const double * const C,
    const double * const Cf,
    const double * const Sf,
    const double * const magSf,
          double * const nonOrthoDeltaCoeffs
);

}

// ************************************************************************* //
#endif

// ************************************************************************* //

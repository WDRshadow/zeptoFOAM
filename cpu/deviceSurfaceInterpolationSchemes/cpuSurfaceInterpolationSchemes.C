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

#include "cpuSurfaceInterpolationSchemes.H"
#include <cstdio>
#include <cmath>

// * * * * * * * * * * * * * * * * CPU Kernels  * * * * * * * * * * * * * * * //

template <int nComps>
void cpuKernels::interpolateVolumeToSurfaceInternal
(
    const int            nInternalFaces,
    const int *    const owners,
    const int *    const neighs,
    const double * const cellValuesSource,
    const double * const weights,
    double * const faceValuesTarget
)
{
    // Computation
    for (int iFace = 0; iFace<nInternalFaces; ++iFace)
    {
        // Extract indices
        int iOwner = owners[iFace];
        int iNeigh = neighs[iFace];

        // Get the interpolation coefficient
        double f1 = weights[iFace];
        double f2 = 1.0 - f1;

        for (int iComp = 0; iComp<nComps; ++iComp)
        {
            faceValuesTarget[iComp + iFace*nComps] =
                (f1*cellValuesSource[iComp + iOwner*nComps] +
                 f2*cellValuesSource[iComp + iNeigh*nComps]);
        }
    }
    return;
}

template <int nComps>
void cpuKernels::interpolateVolumeToSurfaceBoundary
(
    const int            beginFace,
    const int            endFace,
    const int *    const owners,
    const double * const cellValuesSource,
          double * const faceValuesTarget
)
{
    // Computation
    for (int iFace=beginFace; iFace<endFace; ++iFace)
    {
        int iLocFace = iFace - beginFace;

        // Extract indices
        int iOwner = owners[iFace];

        for (int iComp=0; iComp<nComps; ++iComp)
        {
            faceValuesTarget[iComp + iLocFace*nComps] =
                cellValuesSource[iComp + iOwner*nComps];
        }
    }
    return;
}

template <int nComps>
void cpuKernels::computeDotInterpolateInternal
(
    const int            nInternalFaces,
    const int *    const owner,
    const int *    const neighbour,
    const double * const Sf,
    const double * const vf,
    const double * const weights,
          double * const sf
)
{
    for (int iFace=0; iFace<nInternalFaces; ++iFace)
    {
        // Extract indices
        int iOwner = owner[iFace];
	int iNeighbour = neighbour[iFace];

	sf[iFace] = 0.;
        for (int iComp=0; iComp<nComps; ++iComp)
        {
            sf[iFace] += Sf[iComp + iFace*3] * (weights[iFace]*(vf[iComp + iOwner*nComps] - vf[iComp + iNeighbour*nComps]) 
	               + vf[iComp + iNeighbour*nComps]);
        }
    }
}

template <int nComps>
void cpuKernels::computeDotInterpolateBoundary
(
    const int            beginFace,
    const int            endFace,
    const double * const Sf,
    const double * const vf,
          double * const sf
)
{
    for (int iFace = beginFace; iFace<endFace; ++iFace)
    {
        int iLocFace = iFace - beginFace;
	sf[iLocFace] = 0.;
        for (int iComp=0; iComp<nComps; ++iComp)
        {
            sf[iLocFace] += Sf[iComp + iFace*3] * vf[iComp + iLocFace*nComps];
        }
    }
}


void cpuKernels::computeWeightsInternal
(
    const int            nInternalFaces,
    const int    * const owner,
    const int    * const neighbour,
    const double * const C,
    const double * const Cf,
    const double * const Sf,
          double * const w
)
{
    // Computation
    for (int iFace = 0; iFace < nInternalFaces; ++iFace)
    {
        // Extract indices
        int iOwner = owner[iFace];
        int iNeigh = neighbour[iFace];

        double SfdOwn  = Sf[3*iFace+0] * (Cf[3*iFace+0] - C[3*iOwner+0]);
               SfdOwn += Sf[3*iFace+1] * (Cf[3*iFace+1] - C[3*iOwner+1]);
               SfdOwn += Sf[3*iFace+2] * (Cf[3*iFace+2] - C[3*iOwner+2]);
        double SfdNei  = Sf[3*iFace+0] * (C[3*iNeigh+0] - Cf[3*iFace+0]);
               SfdNei += Sf[3*iFace+1] * (C[3*iNeigh+1] - Cf[3*iFace+1]);
               SfdNei += Sf[3*iFace+2] * (C[3*iNeigh+2] - Cf[3*iFace+2]);
        SfdOwn = std::abs(SfdOwn);
        SfdNei = std::abs(SfdNei);
        if (std::abs(SfdOwn + SfdNei) > 1.0e-12)
        {
            w[iFace] = SfdNei/(SfdOwn + SfdNei);
        }
        else
        {
            w[iFace] = 0.5;
        }
    }
    return;
}

void cpuKernels::computeDeltaCoeffsInternal
(
    const int            nInternalFaces,
    const double * const ccDists,
          double * const deltaCoeffs
)
{
    // Computation
    for (int iFace = 0; iFace<nInternalFaces; ++iFace)
    {
        deltaCoeffs[iFace] = 1.0 / ccDists[iFace];
    }
    return;
}

void cpuKernels::computeDeltaCoeffsBoundary
(
    const int            beginFace,
    const int            endFace,
    const double * const cfDists,
          double * const deltaCoeffs
)
{
    // Computation
    for (int iFace = beginFace; iFace < endFace; ++iFace)
    {
        int iLocFace = iFace - beginFace;
        deltaCoeffs[iLocFace] = 1.0 / cfDists[iFace];
    }
    return;
}

void cpuKernels::computeNonOrthoDeltaCoeffsInternal
(
    const int            nInternalFaces,
    const int * const owners,
    const int * const neighs,
    const double * const C,
    const double * const Sf,
    const double * const magSf,
          double * const nonOrthoDeltaCoeffs
)
{
    // Computation
    for (int iFace = 0; iFace<nInternalFaces; ++iFace)
    {
        // Extract indices
        int iOwner = owners[iFace];
        int iNeighs = neighs[iFace];

        double delta;
        double magDelta = 0;
        double unitSf;
        double unitSfDelta = 0;

        for(int i=0; i<3; ++i)
        {
            delta = C[iNeighs*3+i] - C[iOwner*3+i];
            magDelta += delta * delta;
            unitSf = Sf[iFace*3+i]/magSf[iFace];
            unitSfDelta += delta * unitSf;
        }

        magDelta = sqrt(magDelta);
        nonOrthoDeltaCoeffs[iFace] = 1.0 / fmax(unitSfDelta, 0.05*magDelta);
    }
    return;
}

void cpuKernels::computeNonOrthoDeltaCoeffsBoundary
(
    const int            beginFace,
    const int            endFace,
    const int * const owners,
    const double * const C,
    const double * const Cf,
    const double * const Sf,
    const double * const magSf,
          double * const nonOrthoDeltaCoeffs
)
{
    // Computation
    for (int iFace = beginFace; iFace < endFace; ++iFace)
    {
        int iLocFace = iFace - beginFace;
        // Extract indices
        int iOwner = owners[iFace];

        double delta;
        double magDelta = 0;
        double unitSf;
        double unitSfDelta = 0;

        for(int i=0; i<3; ++i)
        {
            delta = Cf[iFace*3+i] - C[iOwner*3+i];
            magDelta += delta * delta;
            unitSf = Sf[iFace*3+i]/magSf[iFace];
            unitSfDelta += delta * unitSf;
        }

        magDelta = sqrt(magDelta);
        nonOrthoDeltaCoeffs[iLocFace] = 1.0 / fmax(unitSfDelta, 0.05*magDelta);
    }
    return;
}

// ************************************************************************* //
// explicit instantation

template void cpuKernels::interpolateVolumeToSurfaceInternal<1>
(
    const int            nInternalFaces,
    const int *    const owners,
    const int *    const neighs,
    const double * const cellValuesSource,
    const double * const weights,
          double * const faceValuesTarget
);

template void cpuKernels::interpolateVolumeToSurfaceInternal<3>
(
    const int            nInternalFaces,
    const int *    const owners,
    const int *    const neighs,
    const double * const cellValuesSource,
    const double * const weights,
          double * const faceValuesTarget
);

template void cpuKernels::interpolateVolumeToSurfaceBoundary<1>
(
    const int            beginFace,
    const int            endFace,
    const int *    const owners,
    const double * const cellValuesSource,
          double * const faceValuesTarget
);

template void cpuKernels::interpolateVolumeToSurfaceBoundary<3>
(
    const int            beginFace,
    const int            endFace,
    const int *    const owners,
    const double * const cellValuesSource,
          double * const faceValuesTarget
);

template void cpuKernels::computeDotInterpolateInternal<1>
(
    const int            nInternalFaces,
    const int *    const owner,
    const int *    const neighbour,
    const double * const Sf,
    const double * const vf,
    const double * const weights,
          double * const sf
);

template void cpuKernels::computeDotInterpolateInternal<3>
(
    const int            nInternalFaces,
    const int *    const owner,
    const int *    const neighbour,
    const double * const Sf,
    const double * const vf,
    const double * const weights,
          double * const sf
);

template void cpuKernels::computeDotInterpolateBoundary<1>
(
    const int            beginFace,
    const int            endFace,
    const double * const Sf,
    const double * const vf,
          double * const sf
);

template void cpuKernels::computeDotInterpolateBoundary<3>
(
    const int            beginFace,
    const int            endFace,
    const double * const Sf,
    const double * const vf,
          double * const sf
);

// ************************************************************************* //
#endif

// ************************************************************************* //

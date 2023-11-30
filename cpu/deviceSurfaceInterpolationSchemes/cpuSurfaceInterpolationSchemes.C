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

// * * * * * * * * * * * * * * * * CPU Kernels  * * * * * * * * * * * * * * * //

template <int nComps>
void cpuKernels::interpolateVolumeToSurface_internalCells
(
    const int            nComp,
    const int            nInternalFaces,
    const int *    const owners,
    const int *    const neighs,
    const double * const cellValuesSource,
    const double * const interpCoeffs,
          double * const faceValuesTarget
)
{
    // Computation
    // printf("nInternalFaces: %d\n", nInternalFaces);
    // printf("nComp: %d\n", nComp);
    for (int iFace = 0; iFace<nInternalFaces; ++iFace)
    {
        // Extract indices
        int iOwner = owners[iFace];
        int iNeigh = neighs[iFace];

        // Get the interpolation coefficient
        double f1 = interpCoeffs[iFace];
        double f2 = 1.0 - f1;

        for (int iComp = 0; iComp<nComps; ++iComp)
        {
            faceValuesTarget[iComp + iFace*nComps] =
                (f1*cellValuesSource[iComp + iOwner*nComps] +
                 f2*cellValuesSource[iComp + iNeigh*nComps]);
	    // printf("%g %g %g %g %g\n", f1, f2, faceValuesTarget[iFace*nComp + iComp],
	    //                            cellValuesSource[iOwner*nComp + iComp],
	    //			          cellValuesSource[iNeigh*nComp + iComp]);
        }
    }
    return;
}

template <int nComps>
void cpuKernels::interpolateVolumeToSurface_boundaryCells
(
    const int            nComp,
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

void cpuKernels::computeDeltaCoeffs_internalCells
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

void cpuKernels::computeDeltaCoeffs_boundaryCells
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

// ************************************************************************* //
// explicit instantation

template void cpuKernels::interpolateVolumeToSurface_internalCells<1>
(
    const int            nComp,
    const int            nInternalFaces,
    const int *    const owners,
    const int *    const neighs,
    const double * const cellValuesSource,
    const double * const interpCoeffs,
          double * const faceValuesTarget
);

template void cpuKernels::interpolateVolumeToSurface_internalCells<3>
(
    const int            nComp,
    const int            nInternalFaces,
    const int *    const owners,
    const int *    const neighs,
    const double * const cellValuesSource,
    const double * const interpCoeffs,
          double * const faceValuesTarget
);

template void cpuKernels::interpolateVolumeToSurface_boundaryCells<1>
(
    const int            nComp,
    const int            beginFace,
    const int            endFace,
    const int *    const owners,
    const double * const cellValuesSource,
          double * const faceValuesTarget
);

template void cpuKernels::interpolateVolumeToSurface_boundaryCells<3>
(
    const int            nComp,
    const int            beginFace,
    const int            endFace,
    const int *    const owners,
    const double * const cellValuesSource,
          double * const faceValuesTarget
);

// ************************************************************************* //
#endif

// ************************************************************************* //

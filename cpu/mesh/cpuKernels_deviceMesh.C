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

#include "cpuKernels_deviceMesh.H"
#include <cmath>

#ifndef have_cuda
// ************************************************************************* //

void cpuKernels::meshComputeDistances_internalCells
(
    const int            nInternalFaces,
    const int    * const owners,
    const int    * const neighs,
    const double * const faceCentres,
    const double * const cellCentres,
          double * const cellCentreDist,
          double * const ownerFaceDist,
          double * const neighFaceDist,
          double * const interpCoeffs
)
{
    // Computation
    for (int iFace = 0; iFace < nInternalFaces; iFace++)
    {
        // Extract indices
        int iOwner = owners[iFace];
        int iNeigh = neighs[iFace];

        // Compute distance along x direction
        double xofDist = faceCentres[3*iFace  + 0] - cellCentres[3*iOwner + 0];
        double xnfDist = faceCentres[3*iFace  + 0] - cellCentres[3*iNeigh + 0];
        double xccDist = cellCentres[3*iOwner + 0] - cellCentres[3*iNeigh + 0];

        // Compute distance along y direction
        double yofDist = faceCentres[3*iFace  + 1] - cellCentres[3*iOwner + 1];
        double ynfDist = faceCentres[3*iFace  + 1] - cellCentres[3*iNeigh + 1];
        double yccDist = cellCentres[3*iOwner + 1] - cellCentres[3*iNeigh + 1];

        // Compute distance along z direction
        double zofDist = faceCentres[3*iFace  + 2] - cellCentres[3*iOwner + 2];
        double znfDist = faceCentres[3*iFace  + 2] - cellCentres[3*iNeigh + 2];
        double zccDist = cellCentres[3*iOwner + 2] - cellCentres[3*iNeigh + 2];

        // Store the distances
        ownerFaceDist[iFace]  = sqrt(xofDist*xofDist + yofDist*yofDist + zofDist*zofDist);
        neighFaceDist[iFace]  = sqrt(xnfDist*xnfDist + ynfDist*ynfDist + znfDist*znfDist);
        cellCentreDist[iFace] = sqrt(xccDist*xccDist + yccDist*yccDist + zccDist*zccDist);
        interpCoeffs[iFace]   = neighFaceDist[iFace] / (neighFaceDist[iFace] + ownerFaceDist[iFace]);
    }

    return;
}

void cpuKernels::meshComputeDistances_boundaryCells
(
    const int            beginFace,
    const int            endFace,
    const int    * const owners,
    const double * const faceCentres,
    const double * const cellCentres,
          double * const ownerFaceDist
)
{
    // Computation
    for (int iFace = beginFace; iFace <= endFace; iFace++)
    {
        // Extract indices
        int iOwner = owners[iFace];

        // Compute distance component by component
        double xofDist = faceCentres[3*iFace  + 0] - cellCentres[3*iOwner + 0];
        double yofDist = faceCentres[3*iFace  + 1] - cellCentres[3*iOwner + 1];
        double zofDist = faceCentres[3*iFace  + 2] - cellCentres[3*iOwner + 2];

        // Store the distances
        ownerFaceDist[iFace]  = sqrt(xofDist*xofDist + yofDist*yofDist + zofDist*zofDist);
    }

    return;
}

void cpuKernels::meshComputeFaceAreas_internalCells
(
    const int            nInternalFaces,
    const double * const faceAreaVectors,
          double * const faceSurfArea
)
{
    // Computation
    for (int iFace = 0; iFace < nInternalFaces; iFace++)
    {
        faceSurfArea[iFace] = sqrt(faceAreaVectors[3 * iFace]     * faceAreaVectors[3 * iFace]     +
                                   faceAreaVectors[3 * iFace + 1] * faceAreaVectors[3 * iFace + 1] +
                                   faceAreaVectors[3 * iFace + 2] * faceAreaVectors[3 * iFace + 2]);
    }
    return;
}

void cpuKernels::meshComputeFaceAreas_boundaryCells
(
    const int            beginFace,
    const int            endFace,
    const double * const faceAreaVectors,
          double * const faceSurfArea
)
{
    // Computation
    for (int iFace = beginFace; iFace <= endFace; iFace++)
    {
        faceSurfArea[iFace] = sqrt(faceAreaVectors[3 * iFace]     * faceAreaVectors[3 * iFace]     +
                                   faceAreaVectors[3 * iFace + 1] * faceAreaVectors[3 * iFace + 1] +
                                   faceAreaVectors[3 * iFace + 2] * faceAreaVectors[3 * iFace + 2]);;
    }
    return;
}

// ************************************************************************* //
#endif

// ************************************************************************* //

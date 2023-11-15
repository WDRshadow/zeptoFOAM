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

#include "cpuKernels_deviceGaussLaplacianSchemes.H"

// * * * * * * * * * * * * * * * * CPU Kernels  * * * * * * * * * * * * * * //

void cpuKernels::fvmLaplacianUncorrected_internalCells
(
    const int            nInternalFaces,
    const int *    const owners,
    const int *    const neighs,
    const double * const gamma,
    const double * const faceAreas,
    const double * const ccDists,
          double *       diag,
          double *       lower,
          double *       upper
)
{
    for(int iFace=0; iFace<nInternalFaces; ++iFace)
    {
        // Get the indices of the previous and the next cell
        int iOwn = owners[iFace];
        int iNgh = neighs[iFace];
    
	// Compute contribution
        double tmp = gamma[iFace]*faceAreas[iFace]/ccDists[iFace];

        // Assembly contributions
        lower[iFace] += tmp;
        upper[iFace] += tmp;
  	diag [iOwn]  -= tmp;
        diag [iNgh]  -= tmp;

	// printf("iface %d, gamma %f, area %f, ccDist %f, lower %f, upper %f\n", 
	//	iFace, gamma[iFace], faceAreas[iFace], ccDists[iFace], lower[iFace], upper[iFace]);
    }
    return;
}

void cpuKernels::fvmLaplacianUncorrected_boundaryCells
(
    const int            beginFace,
    const int            endFace,
    const int *    const owners,
    const double * const faceAreas,
    const double * const ccDists,
          double *       diag,
          double *       source
)
{
    return;
}

// ************************************************************************* //

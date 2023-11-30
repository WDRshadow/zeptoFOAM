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

#include "cpuGaussLaplacianSchemes.H"

// * * * * * * * * * * * * * * * * CPU Kernels  * * * * * * * * * * * * * * //

void cpuKernels::fvmLaplacianUncorrected_internalCells
(
    const int            nInternalFaces,
    const int *    const owners,
    const int *    const neighs,
    const double * const gamma,
    const double * const faceAreas,
    const double * const deltaCoeffs,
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
        double gammaMagSfDeltaCoeffs = gamma[iFace]*faceAreas[iFace]*deltaCoeffs[iFace];

        // Assembly contributions
        lower[iFace] += gammaMagSfDeltaCoeffs;
        upper[iFace] += gammaMagSfDeltaCoeffs;
        diag [iOwn]  -= gammaMagSfDeltaCoeffs;
        diag [iNgh]  -= gammaMagSfDeltaCoeffs;

	// printf("iface %d, gamma %f, area %f, ccDist %f, lower %f, upper %f\n",
	//	iFace, gamma[iFace], faceAreas[iFace], ccDists[iFace], lower[iFace], upper[iFace]);
    }
    return;
}

template <int nComps>
void cpuKernels::fvmLaplacianUncorrected_boundaryCells
(
    const int            beginFace,
    const int            endFace,
    const int *    const owners,
    const double * const gamma,
    const double * const faceAreas,
    const double * const deltaCoeffs,
    const double * const gradientInternalCoeffs,
    const double * const gradientBoundaryCoeffs,
          double *       diag,
          double *       source

)
{
    for(int iFace=beginFace; iFace<endFace; ++iFace)
    {
        // Extract indices
        int iOwner = owners[iFace];
        int iLocFace = iFace - beginFace;

        double gammaMagSf = gamma[iLocFace]*faceAreas[iFace]*deltaCoeffs[iLocFace];

	for(int iComp=0; iComp<nComps; ++iComp)
	{
	    // Error: if we use a single diag array, the contribution needs to be stored in a separate field
            diag[iOwner] -= gammaMagSf*gradientInternalCoeffs[iComp + iLocFace*nComps];
            source[iComp + iOwner*nComps] -= gammaMagSf*gradientBoundaryCoeffs[iComp + iLocFace*nComps];
	}

        // printf("iLocFace %d, gamma %f, faceArea %f, cfDist %f, gradInternal %f, gradientBoundary %f \n", iLocFace, gamma[iLocFace], faceAreas[iFace],
        //      cfDists[iFace], gradientInternalCoeffs[iLocFace], gradientBoundaryCoeffs[iLocFace]);
    }

    return;
}

// ************************************************************************* //
// Explicit instantation

// scalar
template void cpuKernels::fvmLaplacianUncorrected_boundaryCells<1>
(
    const int            beginFace,
    const int            endFace,
    const int *    const owners,
    const double * const gamma,
    const double * const faceAreas,
    const double * const deltaCoeffs,
    const double * const gradientInternalCoeffs,
    const double * const gradientBoundaryCoeffs,
          double *       diag,
          double *       source

);

// vector
template void cpuKernels::fvmLaplacianUncorrected_boundaryCells<3>
(
    const int            beginFace,
    const int            endFace,
    const int *    const owners,
    const double * const gamma,
    const double * const faceAreas,
    const double * const deltaCoeffs,
    const double * const gradientInternalCoeffs,
    const double * const gradientBoundaryCoeffs,
          double *       diag,
          double *       source

);


// ************************************************************************* //

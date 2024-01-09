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

void cpuKernels::fvmLaplacianUncorrectedInternal
(
    const int            nInternalFaces,
    const int *    const owners,
    const int *    const neighs,
    const double * const gamma,
    const double * const faceAreas,
    const double * const deltaCoeffs,
          double * const diag,
          double * const upper
)
{
    for(int facei=0; facei < nInternalFaces; ++facei)
    {
        // Get the indices of the previous and the next cell
        int own = owners[facei];
        int nei = neighs[facei];

        // Compute contribution
        double gammaMagSfDeltaCoeffs = gamma[facei]*faceAreas[facei]*deltaCoeffs[facei];

        // Assembly contributions
        upper[facei] += gammaMagSfDeltaCoeffs;
        diag[own]    -= gammaMagSfDeltaCoeffs;
        diag[nei]    -= gammaMagSfDeltaCoeffs;
    }

    return;
}

template <int nComps>
void cpuKernels::fvmLaplacianUncorrectedBoundary
(
    const int            beginFace,
    const int            endFace,
    const int *    const owners,
    const double * const gamma,
    const double * const faceAreas,
    const double * const deltaCoeffs,
    const double * const gradientInternalCoeffs,
    const double * const gradientBoundaryCoeffs,
          double * const internalCoeffs,
          double * const diag,
          double * const source

)
{
    for(int facei=beginFace; facei < endFace; ++facei)
    {
        // Extract indices
        int own = owners[facei];
        int iLocFace = facei - beginFace;

        double gammaMagSf = gamma[iLocFace]*faceAreas[facei]*deltaCoeffs[iLocFace];

        // Error: if we use a single diag array, the contribution needs to be stored in a separate field
        diag[own] -= gammaMagSf*gradientInternalCoeffs[0 + iLocFace*nComps];

        for(int cmpt=0; cmpt < nComps; ++cmpt)
        {
	    internalCoeffs[cmpt + iLocFace*nComps] -= gammaMagSf*gradientInternalCoeffs[cmpt + iLocFace*nComps];
            source[cmpt + own*nComps] -= gammaMagSf*gradientBoundaryCoeffs[cmpt + iLocFace*nComps];
        }

    }

    return;
}

// ************************************************************************* //
// Explicit instantation

// scalar
template void cpuKernels::fvmLaplacianUncorrectedBoundary<1>
(
    const int            beginFace,
    const int            endFace,
    const int *    const owners,
    const double * const gamma,
    const double * const faceAreas,
    const double * const deltaCoeffs,
    const double * const gradientInternalCoeffs,
    const double * const gradientBoundaryCoeffs,
          double * const internalCoeffs,
          double * const diag,
          double * const source

);

// vector
template void cpuKernels::fvmLaplacianUncorrectedBoundary<3>
(
    const int            beginFace,
    const int            endFace,
    const int *    const owners,
    const double * const gamma,
    const double * const faceAreas,
    const double * const deltaCoeffs,
    const double * const gradientInternalCoeffs,
    const double * const gradientBoundaryCoeffs,
          double * const internalCoeffs,
          double * const diag,
          double * const source

);


// ************************************************************************* //

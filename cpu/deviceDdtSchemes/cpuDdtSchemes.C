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

#include "cpuDdtSchemes.H"

// * * * * * * * * * * * * * * * * CPU Kernels  * * * * * * * * * * * * * * //

template<int nComps>
void cpuKernels::fvmDdtInternal
(
    const int            nCells,
    const double         rDeltaT,
    const double * const Vsc,
    const double * const vfold,
          double * const diag,
          double * const source
)
{
    for(int iCell=0; iCell<nCells; ++iCell)
    {
        const double rDeltaTxVsc = rDeltaT * Vsc[iCell];
        diag[iCell] = rDeltaTxVsc;
        for(int iComp=0; iComp<nComps; ++iComp)
        {
                source[iComp + iCell*nComps] = rDeltaTxVsc * vfold[iComp + iCell*nComps];
        }
    }
    return;
}

template void cpuKernels::fvmDdtInternal<1>
(
    const int            nCells,
    const double         rDeltaT,
    const double * const Vsc,
    const double * const vfold,
          double * const diag,
          double * const source
);

template void cpuKernels::fvmDdtInternal<3>
(
    const int            nCells,
    const double         rDeltaT,
    const double * const Vsc,
    const double * const vfold,
          double * const diag,
          double * const source
);


// ************************************************************************* //

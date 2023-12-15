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

#include "cpuGaussGradSchemes.H"

// * * * * * * * * * * * * * * * * CPU Kernels  * * * * * * * * * * * * * * //

template<int nComps>
void cpuKernels::computeGaussGradInternal
(
    const int            nInternalFaces,
    const int *    const owner,
    const int *    const neighbour,
    const double * const Sf,
    const double * const sf,
          double * const gGrad
)
{
    for(int iFace=0; iFace<nInternalFaces; ++iFace)
    {
        // Get the indices of the previous and the next cell
        int iOwner = owner[iFace];
        int iNeighbour = neighbour[iFace];

    double Sfssf[3*nComps];        for(int iComp=0; iComp<nComps; ++iComp)
    {
        Sfssf[3*iComp + 0] = sf[iFace + iComp] * Sf[iFace];
        Sfssf[3*iComp + 1] = sf[iFace + iComp] * Sf[iFace + 1];
        Sfssf[3*iComp + 2] = sf[iFace + iComp] * Sf[iFace + 2];
    }

    for(int iComp=0; iComp<nComps; ++iComp)
    {
            gGrad[3*iComp +     3*nComps*iOwner] += Sfssf[3*iComp + 0];
        gGrad[3*iComp + 1 + 3*nComps*iOwner] += Sfssf[3*iComp + 1];
        gGrad[3*iComp + 2 + 3*nComps*iOwner] += Sfssf[3*iComp + 2];

        gGrad[3*iComp +     3*nComps*iNeighbour] -= Sfssf[3*iComp + 0];
            gGrad[3*iComp + 1 + 3*nComps*iNeighbour] -= Sfssf[3*iComp + 1];
            gGrad[3*iComp + 2 + 3*nComps*iNeighbour] -= Sfssf[3*iComp + 2];
    }
    }
}


template<int nComps>
void cpuKernels::computeGaussGradBoundary
(
    const int            beginFace,
    const int            endFace,
    const int *    const owner,
    const double * const Sf,
    const double * const sf,
          double * const gGrad
)
{
    for(int iFace=beginFace; iFace<endFace; ++iFace)
    {
        // Extract indices
        int iOwner = owner[iFace];
        int iLocFace = iFace - beginFace;

        double Sfssf[3*nComps];
        for(int iComp=0; iComp<nComps; ++iComp)
        {
            Sfssf[3*iComp + 0] = sf[iLocFace + iComp] * Sf[iFace];
            Sfssf[3*iComp + 1] = sf[iLocFace + iComp] * Sf[iFace + 1];
            Sfssf[3*iComp + 2] = sf[iLocFace + iComp] * Sf[iFace + 2];
        }

        for(int iComp=0; iComp<nComps; ++iComp)
        {
            gGrad[3*iComp +     3*nComps*iOwner] += Sfssf[3*iComp + 0];
            gGrad[3*iComp + 1 + 3*nComps*iOwner] += Sfssf[3*iComp + 1];
            gGrad[3*iComp + 2 + 3*nComps*iOwner] += Sfssf[3*iComp + 2];
        }
    }
}

// -------------- Explicit instantiations ------------------

template void cpuKernels::computeGaussGradInternal<1>
(
    const int            nInternalFaces,
    const int *    const owner,
    const int *    const neighbour,
    const double * const Sf,
    const double * const sf,
          double * const gGrad
);

template void cpuKernels::computeGaussGradBoundary<1>
(
    const int            beginFace,
    const int            endFace,
    const int *    const owner,
    const double * const Sf,
    const double * const sf,
          double * const gGrad
);

// ************************************************************************* //

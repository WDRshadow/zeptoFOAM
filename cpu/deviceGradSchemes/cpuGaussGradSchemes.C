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
    for(int facei=0; facei < nInternalFaces; ++facei)
    {
        // Get the indices of the previous and the next cell
        int own = owner[facei];
        int nei = neighbour[facei];

    double Sfssf[3*nComps];
    for(int cmpt=0; cmpt < nComps; ++cmpt)
    {
        Sfssf[3*cmpt + 0] = sf[facei + cmpt] * Sf[facei];
        Sfssf[3*cmpt + 1] = sf[facei + cmpt] * Sf[facei + 1];
        Sfssf[3*cmpt + 2] = sf[facei + cmpt] * Sf[facei + 2];
    }

    for(int cmpt=0; cmpt < nComps; ++cmpt)
    {
        gGrad[3*cmpt +     3*nComps*own] += Sfssf[3*cmpt + 0];
        gGrad[3*cmpt + 1 + 3*nComps*own] += Sfssf[3*cmpt + 1];
        gGrad[3*cmpt + 2 + 3*nComps*own] += Sfssf[3*cmpt + 2];

        gGrad[3*cmpt +     3*nComps*nei] -= Sfssf[3*cmpt + 0];
        gGrad[3*cmpt + 1 + 3*nComps*nei] -= Sfssf[3*cmpt + 1];
        gGrad[3*cmpt + 2 + 3*nComps*nei] -= Sfssf[3*cmpt + 2];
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
    for(int facei=beginFace; facei < endFace; ++facei)
    {
        // Extract indices
        int own = owner[facei];
        int iLocFace = facei - beginFace;

        double Sfssf[3*nComps];
        for(int cmpt=0; cmpt < nComps; ++cmpt)
        {
            Sfssf[3*cmpt + 0] = sf[iLocFace + cmpt] * Sf[facei];
            Sfssf[3*cmpt + 1] = sf[iLocFace + cmpt] * Sf[facei + 1];
            Sfssf[3*cmpt + 2] = sf[iLocFace + cmpt] * Sf[facei + 2];
        }

        for(int cmpt=0; cmpt < nComps; ++cmpt)
        {
            gGrad[3*cmpt +     3*nComps*own] += Sfssf[3*cmpt + 0];
            gGrad[3*cmpt + 1 + 3*nComps*own] += Sfssf[3*cmpt + 1];
            gGrad[3*cmpt + 2 + 3*nComps*own] += Sfssf[3*cmpt + 2];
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

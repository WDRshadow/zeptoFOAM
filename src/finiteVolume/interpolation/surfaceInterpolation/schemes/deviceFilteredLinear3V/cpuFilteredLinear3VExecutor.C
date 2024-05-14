/*---------------------------------------------------------------------------*  =========                 |
  \      /  F ield         | OpenFOAM: The Open Source CFD Toolbox
   \    /   O peration     |
    \  /    A nd           | www.openfoam.com
     \/     M anipulation  |
-------------------------------------------------------------------------------
    Copyright (C) 2011-2017 OpenFOAM Foundation
    Copyright (C) 2016-2022 OpenCFD Ltd.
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

#include "cpuFilteredLinear3VExecutor.H"

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

namespace Foam
{
    // * * * * * * * * * * * * Public Member Functions * * * * * * * * * * * * * //

void cpuFilteredLinear3VExecutor::filteredLinear3VWeightsCalculation
(
    deviceField<scalar>& pWeights,
    const deviceField<scalar>& CDweightsInt,
    const deviceField<scalar>& faceFluxInt
) const
{
    for(label face = 0; face < pWeights.size(); face++)
    {
        pWeights[face] =
            pWeights[face]*CDweightsInt[face]
          + (1.0 - pWeights[face])*((faceFluxInt[face] >= 0)? 1: 0);
    }
    return;
}

void cpuFilteredLinear3VExecutor::filteredLinear3VCalcLimiter
(
    const scalar k,
    const deviceField<label>& owner,
    const deviceField<label>& neighbour,
    const deviceField<vector>& C,
    const deviceField<vector>& vfInt,
    const deviceField<tensor>& gradcInt,
    deviceField<scalar>& pLim
) const
{
    for(label face = 0; face < pLim.size(); face++)
    {
        label own = owner[face];
        label nei = neighbour[face];

        // Difference across face
        vector dfV = vfInt[nei] - vfInt[own];
        // Scalar difference across the face
        // in the direction in which the difference is largest
        scalar df = dfV & dfV;
        // Twice differences across face-neighbour cells
        // in the direction in which the face-difference is largest
        scalar dP = 2*(dfV & ((C[nei] - C[own]) & gradcInt[own]));
        scalar dN = 2*(dfV & ((C[nei] - C[own]) & gradcInt[nei]));
        // Calculate the limiter
        scalar limiter = 1 - k*(dN - df)*(dP - df)/max(sqr(dN + dP), SMALL);

        // Limit the limiter between linear and upwind
        pLim[face] = (limiter < 0) ? 0 : (1 < limiter) ? 1 : limiter;
    }
    return;
}

void cpuFilteredLinear3VExecutor::filteredLinear3VCalcBouLimiter
(
    const scalar k,
    const deviceField<vector>& plPhiP,
    const deviceField<vector>& plPhiN,
    const deviceField<tensor>& pGradcP,
    const deviceField<tensor>& pGradcN,
    deviceField<vector>& pd,
    deviceField<scalar>& pbLim
) const
{
    for(label face=0;face<pbLim.size();face++)
    {
        // Difference across face
        vector dfV = plPhiN[face] - plPhiP[face];
        // Scalar difference across the face
        // in the direction in which the difference is largest
        scalar df = dfV & dfV;
        // Twice differences across face-neighbour cells
        // in the direction in which the face-difference is largest
        scalar dP = 2*(dfV & (pd[face] & pGradcP[face]));
        scalar dN = 2*(dfV & (pd[face] & pGradcN[face]));
        // Calculate the limiter
        scalar limiter = 1 - k*(dN - df)*(dP - df)/max(sqr(dN + dP), SMALL);

        // Limit the limiter between linear and upwind
        pbLim[face] = (limiter < 0) ? 0 : (1 < limiter) ? 1 : limiter;
    }
    return;
}

// * * * * * * * * * * * * * Explicit instantiations  * * * * * * * * * * * //

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

} // End namespace Foam

// ************************************************************************* //


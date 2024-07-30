/*---------------------------------------------------------------------------*\
-------------------------------------------------------------------------------
    Copyright (C) 2023-2024 CINECA
    Copyright (C) 2011-2016 OpenFOAM Foundation
-------------------------------------------------------------------------------
License
    This file is part of zeptoFOAM.

    zeptoFOAM is free software: you can redistribute it and/or modify
    it under the terms of the GNU General Public License as published by
    the Free Software Foundation, either version 3 of the License, or
    (at your option) any later version.

    zeptoFOAM is distributed in the hope that it will be useful, but
    WITHOUT ANY WARRANTY; without even the implied warranty of MERCHANTABILITY
    or FITNESS FOR A PARTICULAR PURPOSE.  See the GNU General Public License
    for more details.

    You should have received a copy of the GNU General Public License
    along with zeptoFOAM.
    If not, see <http://www.gnu.org/licenses/>.

\*---------------------------------------------------------------------------*/

#include "cpuLinearUpwindExecutor.H"

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

namespace Foam
{

// * * * * * * * * * * * *  Public Member Functions * * * * * * * * * * * *  //

void cpuLinearUpwindExecutor::computeSfCorrInternal
(
    const deviceField<label>& owner,
    const deviceField<label>& neighbour,
    const deviceField<vector>& C,
    const deviceField<vector>& Cf,
    const deviceField<scalar>& faceFlux,
    const deviceField<tensor>& gradVf,
    deviceField<vector>& sfCorr
) const
{
    const label nFaces = faceFlux.size();
    for(label facei=0; facei<nFaces; ++facei)
    {
        const label celli =
            (faceFlux[facei] > 0) ? owner[facei] : neighbour[facei];
            sfCorr[facei] = (Cf[facei] - C[celli]) & gradVf[celli];
    }
}

void cpuLinearUpwindExecutor::computeSfCorrBoundary
(
    const label beginFace,
    const deviceField<label>& owner,
    const deviceField<vector>& iC,
    const deviceField<vector>& pCf,
    const deviceField<vector>& pd,
    const deviceField<scalar>& pfaceFlux,
    const deviceField<tensor>& igradVf,
    const deviceField<tensor>& pgradVf,
    const deviceField<tensor>& pgradVfNei,
    deviceField<vector>& psfCorr
) const
{
    const label nFaces = pfaceFlux.size();
    for(label facei=0; facei<nFaces; ++facei)
    {
        const label own = owner[beginFace + facei];

        if (pfaceFlux[facei] > 0)
        {
            psfCorr[facei] = (pCf[facei] - iC[own]) & igradVf[own];
        }
        else
        {
            psfCorr[facei] =
                (pCf[facei] - pd[facei] - iC[own]) & pgradVfNei[facei];
        }
    }
}

// * * * * * * * * * * * * * Explicit instantiations  * * * * * * * * * * * //

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

} // End namespace Foam

// ************************************************************************* //


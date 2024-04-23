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

#include "cpuAdjustPhiExecutor.H"

// * * * * * * * * * * * * Public Member Functions * * * * * * * * * * * * * //

void Foam::cpuAdjustPhiExecutor::massInOut
(
    const label nPatchFaces,
    const deviceField<scalar>& pphi,
    scalar& massIn,
    scalar& massOut
) const
{
    for (label facei = 0; facei < nPatchFaces; ++facei)
    {
        if (pphi[facei] < 0.0)
        {
            massIn -= pphi[facei];
        }
        else
        {
            massOut += pphi[facei];
        }
    }
    return;
}

void Foam::cpuAdjustPhiExecutor::adjustPhi
(
    const label nPatchFaces,
    const scalar massCorr,
    deviceField<scalar>& pphi
) const
{
    for (label facei = 0; facei < nPatchFaces; ++facei)
    {
        if (pphi[facei] > 0.0)
        {
            pphi[facei] *= massCorr;
        }
    }
    return;
}

// * * * * * * * * * * * * * Explicit instantiations  * * * * * * * * * * * //

// ************************************************************************* //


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

#include "cpuMeshExecutor.H"
#include "deviceMesh.H"
#include "deviceGeometricField.H"

// * * * * * * * * * * * * Public Member Functions * * * * * * * * * * * * * //

void Foam::cpuMeshExecutor::makeOwnerFaceDistInternal
(
    const deviceMesh& mesh,
    deviceField<scalar>& iownerFaceDist
) const
{
    const deviceField<vector>& iCf = mesh.Cf().internalField();
    const deviceField<vector>& iC  = mesh.C().internalField();
    for (label facei = 0; facei < mesh.nInternalFaces(); facei++)
    {
        iownerFaceDist[facei]  = mag(iCf[facei] - iC[mesh.owner()[facei]]);
    }
    return;
}

void Foam::cpuMeshExecutor::makeOwnerFaceDistBoundary
(
    const deviceMesh& mesh,
    devicePatchField<scalar>& pownerFaceDist
) const
{
    const label patchi = pownerFaceDist.patch().index();

    const deviceField<vector>& pCf = mesh.Cf().boundaryField()[patchi];
    const deviceField<vector>& iC  = mesh.C().internalField();
    const deviceField<vector>& pSf = mesh.Sf().boundaryField()[patchi];
    const deviceField<scalar>& pmagSf = mesh.magSf().boundaryField()[patchi];
    for (int facei = 0; facei < mesh.boundaryMesh()[patchi].size(); facei++)
    {
        label faceiAbs = facei + mesh.boundaryMesh()[patchi].begin();
        vector n = pSf[facei]/pmagSf[facei];
        vector delta = pCf[facei] - iC[mesh.owner()[faceiAbs]];

        // Store the distances
        pownerFaceDist[faceiAbs] = delta & n;
    }
    return;
}

//- Compute distance between face centre and neighbour cell centre
void Foam::cpuMeshExecutor::makeNeighFaceDist
(
    const deviceMesh& mesh,
    deviceField<scalar>& neighFaceDist
) const
{
    const deviceField<vector>& iCf = mesh.Cf().internalField();
    const deviceField<vector>& iC  = mesh.C().internalField();
    for (label facei = 0; facei < mesh.nInternalFaces(); facei++)
    {
        neighFaceDist[facei]  = mag(iCf[facei] - iC[mesh.neighbour()[facei]]);
    }
    return;
}

//- Compute distance between the centres of neighbouring cells
void Foam::cpuMeshExecutor::makeCellCentreDist
(
    const deviceMesh& mesh,
    deviceField<scalar>& cellCentreDist
) const
{
    const deviceField<vector>& iCf = mesh.Cf().internalField();
    const deviceField<vector>& iC  = mesh.C().internalField();
    for (label facei = 0; facei < mesh.nInternalFaces(); facei++)
    {
        cellCentreDist[facei] = mag(iC[mesh.owner()[facei]] - iC[mesh.neighbour()[facei]]);
    }
    return;
}

// * * * * * * * * * * * * * Explicit instantiations  * * * * * * * * * * * //

// ************************************************************************* //


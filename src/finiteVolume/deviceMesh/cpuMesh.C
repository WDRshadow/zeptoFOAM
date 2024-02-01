/*---------------------------------------------------------------------------*\
  =========                 |
  \\      /  F ield         | OpenFOAM: The Open Source CFD Toolbox
   \\    /   O peration     |
    \\  /    A nd           | www.openfoam.com
     \\/     M anipulation  |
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

#include "deviceMesh.H"
#include "kernels.H"
#include "cpuField.H"

// * * * * * * * * * * * *  Public Member Functions * * * * * * * * * * * *  //

// This function is used to update the values of the distances and face areas.
template <template <class> class deviceField>
void Foam::deviceMesh<deviceField>::computeDistancesAndFaceAreas()
{
    // Computation
    for (label facei = 0; facei < nInternalFaces_; facei++)
    {
        ownerFaceDist_[facei]  = mag(Cf_[facei] - C_[owner_[facei]]);
        neighFaceDist_[facei]  = mag(Cf_[facei] - C_[neighbour_[facei]]);
        cellCentreDist_[facei] = mag(C_[owner_[facei]] - C_[neighbour_[facei]]);

        magSf_[facei] = mag(Sf_[facei]);
    }

    for (int patchId = 0; patchId < boundaryMesh_.size(); patchId++)
    {
        const int beginFace = boundaryMesh_[patchId].begin();
        const int endFace = boundaryMesh_[patchId].end();
        for (int facei = beginFace; facei <= endFace; facei++)
        {
            magSf_[facei] = mag(Sf_[facei]);

            vector n = Sf_[facei]/magSf_[facei];
            vector delta = Cf_[facei] - C_[owner_[facei]];

            // Store the distances
            ownerFaceDist_[facei] = delta & n;

        }
        deviceSynchronize();
    }
    return;
};

// This function computes lists for cell loops.
template <template <class> class deviceField>
void Foam::deviceMesh<deviceField>::computeCellLoopLists()
{
#ifdef __CELLLOOPGRADIENT__
    /* kernels::ComputeCellLoopLists
    (
        nCells_,
        nInternalFaces_,
        owner_,
        neighbour_,
        ownerList_,
        neighList_
    );
    kernels::LDUSYSComputeCellLoopStarts
    (
        nCells_,
        nInternalFaces_,
        owner_,
        neighbour_,
        ownerList_,
        neighList_,
        ownerStart_,
        neighStart_
    ); */
#endif
    return;
};

// * * * * * * * * * * * *  Explicit instantiations * * * * * * * * * * * *  //

template void Foam::deviceMesh<Foam::cpuField>::computeDistancesAndFaceAreas();
template void Foam::deviceMesh<Foam::cpuField>::computeCellLoopLists();

// ************************************************************************* //

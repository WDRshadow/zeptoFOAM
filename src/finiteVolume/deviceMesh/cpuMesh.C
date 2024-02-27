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

#include "zero.H"

#include "deviceMesh.H"
#include "kernels.H"
#include "cpuField.H"
#include "deviceSurfaceField.H"
#include "deviceVolumeField.H"

// * * * * * * * * * * * *  Public Member Functions * * * * * * * * * * * *  //

//- Compute distance between face centre and owner cell centre
template <template <class> class deviceField>
void Foam::deviceMesh<deviceField>::makeOwnerFaceDist() const
{
    this->ownerFaceDist_ = new deviceSurfaceField<deviceField, scalar>("ownerFaceDist", *this);
    // Computation
    const vector* CfPtr = Cf().internalField().cdata();
    const vector* CPtr  = C().internalField().cdata();
    scalar* ofDistPtr = this->ownerFaceDist_->internalField().data();
    for (label facei = 0; facei < nInternalFaces_; facei++)
    {
        ofDistPtr[facei]  = mag(CfPtr[facei] - CPtr[owner_[facei]]);
    }

    for (int patchId = 0; patchId < boundaryMesh_.size(); patchId++)
    {
        const vector* CfPtr = Cf().internalField().cdata();
        const vector* SfPtr = Sf().internalField().cdata();
        const scalar* magSfPtr = magSf().internalField().cdata();
        scalar* ofDistPtr = this->ownerFaceDist_->boundaryField()[patchId].data();
        for (int facei = 0; facei < boundaryMesh_[patchId].size(); facei++)
        {
            label faceiAbs = facei + boundaryMesh_[patchId].begin();
            vector n = SfPtr[facei]/magSfPtr[facei];
            vector delta = CfPtr[facei] - CPtr[owner_[faceiAbs]];

            // Store the distances
            ofDistPtr[faceiAbs] = delta & n;
        }
    }
    return;
}

//- Compute distance between face centre and neighbour cell centre
template <template <class> class deviceField>
void Foam::deviceMesh<deviceField>::makeNeighFaceDist() const
{
    this->neighFaceDist_ = new deviceField<scalar>(this->mesh_.nInternalFaces(), Zero);
    // Computation
    const vector* CfPtr = Cf().internalField().cdata();
    const vector* CPtr  = C().internalField().cdata();
    for (label facei = 0; facei < nInternalFaces_; facei++)
    {
        neighFaceDist_->data()[facei]  = mag(CfPtr[facei] - CPtr[neighbour_[facei]]);
    }
    return;
}

//- Compute distance between the centres of neighbouring cells
template <template <class> class deviceField>
void Foam::deviceMesh<deviceField>::makeCellCentreDist() const
{
    this->cellCentreDist_ = new deviceField<scalar>(this->mesh_.nInternalFaces(), Zero);
    // Computation
    const vector* CfPtr = Cf().internalField().cdata();
    const vector* CPtr  = C().internalField().cdata();
    for (label facei = 0; facei < nInternalFaces_; facei++)
    {
        cellCentreDist_->data()[facei] = mag(CPtr[owner_[facei]] - CPtr[neighbour_[facei]]);
    }
    return;
}

// This function computes lists for cell loops.
template <template <class> class deviceField>
void Foam::deviceMesh<deviceField>::computeCellLoopLists() const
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

template void Foam::deviceMesh<Foam::cpuField>::makeOwnerFaceDist() const;
template void Foam::deviceMesh<Foam::cpuField>::makeNeighFaceDist() const;
template void Foam::deviceMesh<Foam::cpuField>::makeCellCentreDist() const;

template void Foam::deviceMesh<Foam::cpuField>::computeCellLoopLists() const;

// ************************************************************************* //

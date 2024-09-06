/*---------------------------------------------------------------------------*\
-------------------------------------------------------------------------------
    Copyright (C) 2023-2024 CINECA
    Copyright (C) 2011-2017,2022 OpenFOAM Foundation
    Copyright (C) 2016-2023 OpenCFD Ltd.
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

#include "deviceMesh.H"
#include "deviceField.H"
#include "deviceGeometricField.H"
#include "cellList.H"

#ifdef have_cuda
Foam::deviceMeshExecutor Foam::deviceMesh::exec_ = cudaMeshExecutor();
#else
Foam::deviceMeshExecutor Foam::deviceMesh::exec_ = cpuMeshExecutor();
#endif

// * * * * * * * * * * * * * * * Constructors  * * * * * * * * * * * * * * * //

Foam::deviceMesh::deviceMesh( fvMesh& mesh ):
    deviceSurfaceInterpolation(*this),
    mesh_(mesh),
    boundaryMesh_(mesh),
    nCells_(mesh.nCells()),
    nFaces_(mesh.nFaces()),
    nInternalFaces_(mesh.nInternalFaces()),
    nBoundaryFaces_(mesh.nFaces() - mesh.nInternalFaces()),
    owner_(mesh.nFaces(), const_cast<label*>( mesh.owner().cdata())),
    neighbour_(mesh.nInternalFaces(), const_cast<label*>(mesh.neighbour().cdata())),
    losort_(nullptr),
    VPtr_(nullptr),
    CPtr_(nullptr),
    magSfPtr_(nullptr),
    CfPtr_(nullptr),
    SfPtr_(nullptr),
    cellCentreDist_(nullptr),
    ownerFaceDist_(nullptr),
    neighFaceDist_(nullptr),
    cellFaces_(nullptr), //(mesh.nCells()),
    cellFacesStart_(nullptr),
    extFacesToPatch_(nullptr),
    locToGlobFaceIdx_(nullptr)
{
};

// * * * * * * * * * * * * * * * Destructors  * * * * * * * * * * * * * * * //

Foam::deviceMesh::~deviceMesh()
{
}

// * * * * * * * * * * * * * Public Member Functions  * * * * * * * * * * * //

void Foam::deviceMesh::makeLosort() const
{
    // Copying in the surface area vectors from OpenFOAM mesh
    this->losort_ = new deviceField<label>(this->nInternalFaces_);
    this->losort_->copyIn(this->mesh_.lduAddr().losortAddr().cdata());
}

void Foam::deviceMesh::makeV() const
{
    this->VPtr_ = new deviceField<scalar>
    (
        this->mesh_.nCells(),
        const_cast<scalar*>(this->mesh_.cellVolumes().cdata())
    );
}

void Foam::deviceMesh::makeSf() const
{
    // Copying in the surface area vectors from OpenFOAM mesh
    this->SfPtr_ = new deviceSurfaceVectorField("Sf", *this);
    this->SfPtr_->copyIn(this->mesh_.Sf());
}

void Foam::deviceMesh::makeMagSf() const
{
    this->magSfPtr_ = new deviceSurfaceScalarField("magSf", *this);
    this->magSfPtr_->copyIn(this->mesh_.magSf());
}

void Foam::deviceMesh::makeC() const
{
    this->CPtr_ = new deviceVolVectorField("C", *this);
    this->CPtr_->copyIn(this->mesh_.C());
}

void Foam::deviceMesh::makeCf() const
{
    this->CfPtr_ = new deviceSurfaceVectorField("Cf", *this);
    this->CfPtr_->copyIn(this->mesh_.Cf());
}

void Foam::deviceMesh::makeOwnerFaceDist() const
{

    this->ownerFaceDist_ = new deviceSurfaceScalarField("ownerFaceDist", *this);
    deviceField<scalar>& iownerFaceDist = this->ownerFaceDist_->internalField();

    std::visit([this, &iownerFaceDist](const auto& exec)
                { exec.makeOwnerFaceDistInternal(*this, iownerFaceDist); },
                    exec_);

    for (int patchi = 0; patchi < this->boundaryMesh().size(); patchi++)
    {
        devicePatchField<scalar>& pownerFaceDist = this->ownerFaceDist_->boundaryField()[patchi];

        std::visit([this, &pownerFaceDist](const auto& exec)
                    { exec.makeOwnerFaceDistBoundary(*this, pownerFaceDist); },
                        exec_);

    }

    return;
};

void Foam::deviceMesh::makeNeighFaceDist() const
{
    this->neighFaceDist_ = new deviceField<scalar>(this->mesh_.nInternalFaces(), Zero);
    deviceField<scalar>& neighFaceDist = *(this->neighFaceDist_);

    std::visit([this, &neighFaceDist](const auto& exec)
                { exec.makeNeighFaceDist(*this, neighFaceDist); },
                    exec_);

    return;
};

void Foam::deviceMesh::makeCellCentreDist() const
{
    this->cellCentreDist_ = new deviceField<scalar>(this->mesh_.nInternalFaces(), Zero);
    deviceField<scalar>& cellCentreDist = *(this->cellCentreDist_);

    std::visit([this, &cellCentreDist](const auto& exec)
                { exec.makeCellCentreDist(*this, cellCentreDist); },
                    exec_);

    return;
};

const Foam::deviceField<Foam::label>& Foam::deviceMesh::cellFaces() const
{
    if(!cellFaces_)
    {
        getCellFaces();
    }

    return *cellFaces_;
}

const Foam::deviceField<Foam::label>& Foam::deviceMesh::cellFacesStart() const
{
    if(!cellFacesStart_)
    {
        getCellFaces();
    }

    return *cellFacesStart_;
}

const Foam::deviceField<Foam::label>& Foam::deviceMesh::extFacesToPatch() const
{
    if(!extFacesToPatch_)
    {
        getCellFaces();
    }

    return *extFacesToPatch_;
}

const Foam::deviceField<Foam::label>& Foam::deviceMesh::locToGlobFaceIdx() const
{
    if(!locToGlobFaceIdx_)
    {
        getCellFaces();
    }

    return *locToGlobFaceIdx_;
}

// * * * * * * * * * * * * * Private Member Functions  * * * * * * * * * * * //

void Foam::deviceMesh::getCellFaces() const
{
    const cellList& faceCellsFoam = openFoamMesh().cells();

    labelList cellFacesStart(nCells_+1);
    
    label totNfaces = 0;

    for(label cellIdx=0; cellIdx<nCells_+1; ++cellIdx)
    {
        // const cell& celli = faceCellsFoam[cellIndex];        
        // cellFaces_.set(cellIndex, new deviceField<label>(celli.size(), celli.cdata()));
        cellFacesStart[cellIdx] = totNfaces;
        totNfaces += faceCellsFoam[cellIdx].nFaces();
    }

    const label nExtFaces = nFaces_ - nInternalFaces_;
    labelList extFacesToPatchFoam(nExtFaces, Zero);
    labelList locToGlobFoam(nExtFaces, Zero);
    for(label facei=0; facei<nExtFaces; ++facei)
    {
        const label extFacei = facei + nInternalFaces_;
        const label patchIdx = openFoamMesh().boundaryMesh().whichPatch(extFacei);
        extFacesToPatchFoam[facei] = patchIdx;
        locToGlobFoam[facei] = openFoamMesh().boundaryMesh()[patchIdx].whichFace(extFacei);
    }

    if(!cellFacesStart_) cellFacesStart_ = new deviceField<label>(nCells_+1, cellFacesStart.cdata());
    if(!cellFaces_) cellFaces_ = new deviceField<label>(totNfaces);
    if(!extFacesToPatch_) extFacesToPatch_ = new deviceField<label>(nExtFaces, extFacesToPatchFoam.cdata());
    if(!locToGlobFaceIdx_) locToGlobFaceIdx_ = new deviceField<label>(nExtFaces, locToGlobFoam.cdata());

    totNfaces = 0;
    forAll(faceCellsFoam, cellIdx)
    {
        cellFaces_->copyIn(faceCellsFoam[cellIdx].cdata(), faceCellsFoam[cellIdx].nFaces(), cellFacesStart[cellIdx]);
    }
}

// * * * * * * * * * * * * * Non-member functions  * * * * * * * * * * * //

// ************************************************************************* //

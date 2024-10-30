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
    extFacesToPatch_(nullptr),
    globToLocFaceIdx_(nullptr),
    faceColoringAvailablr_(false)
{
};

// * * * * * * * * * * * * * * * Destructors  * * * * * * * * * * * * * * * //

Foam::deviceMesh::~deviceMesh()
{
    if(extFacesToPatch_)
    {
        delete extFacesToPatch_;
    }

    if(globToLocFaceIdx_)
    {
        delete globToLocFaceIdx_;
    }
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

const Foam::deviceField<Foam::label>& Foam::deviceMesh::extFacesToPatch() const
{
    if(!extFacesToPatch_)
    {
        getFacesIndices();
    }

    return *extFacesToPatch_;
}

const Foam::deviceField<Foam::label>& Foam::deviceMesh::globToLocFaceIdx() const
{
    if(!globToLocFaceIdx_)
    {
        getFacesIndices();
    }

    return *globToLocFaceIdx_;
}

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
        getCellFacesStart();
    }

    return *cellFacesStart_;
}


//- Read faceColoring from dictionary
void Foam::deviceMesh::loadFaceColoring() const
{
    if(!faceColoringAvailablr_)
    {       
        fileName baseFilePath
        (
            mesh_.time().path() + "/" +
            mesh_.time().constant() + "/" +
            mesh_.meshSubDir
        );

        if(fileHandler().isFile(baseFilePath + "/faceColoring"))
        {
            Info << "loading faceColoring ..." << nl;
            
            IOList<labelList> cellFacesPatch
            (
                IOobject
                (
                    "cellFacesPatch",
                    mesh_.time().findInstance(mesh_.meshDir(), "cellFacesPatch"),
                    mesh_.meshSubDir,
                    mesh_,
                    IOobject::MUST_READ,
                    IOobject::NO_WRITE
                )
            );

            IOList<labelList> cellFacesStartPatch
            (
                IOobject
                (
                    "cellFacesStartPatch",
                    mesh_.time().findInstance(mesh_.meshDir(), "cellFacesStartPatch"),
                    mesh_.meshSubDir,
                    mesh_,
                    IOobject::MUST_READ,
                    IOobject::NO_WRITE
                )
            );
            
            IOList<labelList> faceColoringPatch
            (
                IOobject
                (
                    "faceColoring",
                    mesh_.time().findInstance(mesh_.meshDir(), "faceColoring"),
                    mesh_.meshSubDir,
                    mesh_,
                    IOobject::MUST_READ,
                    IOobject::NO_WRITE
                )
            );

            for(label patchi=0; patchi<this->boundaryMesh().size(); ++patchi)
            {
                const devicePatch& patch = this->boundaryMesh()[patchi];
                
                labelList& cellFaces = cellFacesPatch[patch.index()];
                patch.cellFaces_ = new deviceField<label>(cellFaces.size(), cellFaces.cdata());

                labelList& cellFacesStart = cellFacesStartPatch[patch.index()];
                patch.cellFacesStart_ = new deviceField<label>(cellFacesStart.size(), cellFacesStart.cdata());
                
                labelList& faceColoring = faceColoringPatch[patch.index()];
                patch.faceColoring_ = new deviceField<label>(faceColoring.size(), faceColoring.cdata());
            }

            faceColoringAvailablr_ = true;
        }
    }
}


// * * * * * * * * * * * * * Private Member Functions  * * * * * * * * * * * //

void Foam::deviceMesh::getFacesIndices() const
{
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

    if(!extFacesToPatch_) extFacesToPatch_ = new deviceField<label>(nExtFaces, extFacesToPatchFoam.cdata());
    if(!globToLocFaceIdx_) globToLocFaceIdx_ = new deviceField<label>(nExtFaces, locToGlobFoam.cdata());
}

void Foam::deviceMesh::getCellFaces() const
{
    labelIOList hostCellFaces
    (
        IOobject
        (
            "cellFaces",
            openFoamMesh().time().findInstance(openFoamMesh().meshDir(), "cellFaces"),
            // meshSubDir,
            openFoamMesh(),
            IOobject::MUST_READ,
            IOobject::NO_WRITE
        )
    );

    cellFaces_ = new deviceField<label>(hostCellFaces.size(), hostCellFaces.cdata());
}

void Foam::deviceMesh::getCellFacesStart() const
{
    labelIOList hostCellFacesStart
    (
        IOobject
        (
            "cellFacesStart",
            openFoamMesh().time().findInstance(openFoamMesh().meshDir(), "cellFacesStart"),
            // meshSubDir,
            openFoamMesh(),
            IOobject::MUST_READ,
            IOobject::NO_WRITE
        )
    );

    cellFacesStart_ = new deviceField<label>(hostCellFacesStart.size(), hostCellFacesStart.cdata());
}

// * * * * * * * * * * * * * Non-member functions  * * * * * * * * * * * //

// ************************************************************************* //

/*---------------------------------------------------------------------------*\
-------------------------------------------------------------------------------
    Copyright (C) 2023-2024 CINECA
    Copyright (C) 2011-2016 OpenFOAM Foundation
    Copyright (C) 2020-2022 OpenCFD Ltd.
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

#include "devicePatch.H"

// * * * * * * * * * * * * * * * Constructors  * * * * * * * * * * * * * * * //

// Default constructor for the class (empty)
/*Foam::devicePatch::devicePatch():
    name_ ("uninitialized"),
    type_ ("unknown"),
    index_(0),
    begin_(0),
    end_  (0),
    size_ (0),
    faceCells_(0),
    cellFaces_(nullptr),
    cellFacesStart_(nullptr),
    faceColoring_(nullptr)
{
};*/

// Constructor for the class
Foam::devicePatch::devicePatch
(
    const word& name,
    const word& type,
    label       index,
    label       begin,
    label       end,
    fvMesh& mesh
):
    name_ (name),
    type_ (type),
    index_(index),
    begin_(begin),
    end_  (end),
    size_ (end-begin),
    mesh_(mesh),
    faceCells_(end-begin, &mesh.owner().cdata()[begin]),
    cellFaces_(nullptr),
    cellFacesStart_(nullptr),
    faceColoring_(nullptr)
{    
    if (type == "empty")
    {
        end_  = begin_;
        size_ = 0;
    }
};

// * * * * * * * * * * * * * * * Destructors  * * * * * * * * * * * * * * * //

Foam::devicePatch::~devicePatch()
{
    /*if(faceCells_)
    {
        delete faceCells_;
    }*/

    if(cellFaces_)
    {
        delete cellFaces_;
    }

    if(cellFacesStart_)
    {
        delete cellFacesStart_;
    }

    if(faceColoring_)
    {
        delete faceColoring_;
    }
}

// * * * * * * * * * * * * * Public Member Functions  * * * * * * * * * * * //

const Foam::deviceField<Foam::label>& Foam::devicePatch::cellFaces() const
{
    if(!cellFaces_)
    {
        fileName filePath
        (
            mesh_.time().path() + "/" +
            mesh_.time().constant() + "/" +
            mesh_.meshSubDir + "/cellFacesPatch"
        );

        if(fileHandler().isFile(filePath))
        {
            Info << "Reading cellFaces for patch " << index_ << "..." << nl;
            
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
            labelList& cellFaces = cellFacesPatch[index_];
            cellFaces_ = new deviceField<label>(cellFaces.size(), cellFaces.cdata());
        }
        else
        {
            getCellFaces();
        }
    }

    return *cellFaces_;
}

const Foam::deviceField<Foam::label>& Foam::devicePatch::cellFacesStart() const
{
    if(!cellFacesStart_)
    {
        fileName filePath
        (
            mesh_.time().path() + "/" +
            mesh_.time().constant() + "/" +
            mesh_.meshSubDir + "/cellFacesStartPatch"
        );

        if(fileHandler().isFile(filePath))
        {
            Info << "Reading cellFacesStart for patch " << index_ << "..." << nl;
            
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
            labelList& cellFacesStart = cellFacesStartPatch[index_];
            cellFacesStart_ = new deviceField<label>(cellFacesStart.size(), cellFacesStart.cdata());
        }
        else
        {
            getCellFaces();
        }
    }

    return *cellFacesStart_;
}

const Foam::deviceField<Foam::label>& Foam::devicePatch::faceColoring() const
{
    if(!faceColoring_)
    {
        Info << "Reading faceColoring for patch " << index_ << "..." << nl;
        
        fileName filePath
        (
            mesh_.time().path() + "/" +
            mesh_.time().constant() + "/" +
            mesh_.meshSubDir + "/faceColoring"
        );

        if(fileHandler().isFile(filePath))
        {
            IOList<labelList> faceColoring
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
            labelList& faceColoringI = faceColoring[index_];
            faceColoring_ = new deviceField<label>(faceColoringI.size(), faceColoringI.cdata());
        }
        else
        {
            getCellFaces();
        };
    }

    return *faceColoring_;
}

// * * * * * * * * * * * * * Private Member Functions  * * * * * * * * * * * //

void Foam::devicePatch::getCellFaces() const
{
    Info << "Computing faceColoring for patch " << index_ << " ..." << nl;

    const cellList& cells = mesh_.cells();

    const labelList& faceCellsFoam = mesh_.boundary()[this->index()].faceCells();

    labelList cellFacesStart(size_ + 1);

    label totNfaces = 0;
    cellFacesStart[0] = 0;

    for(label i=0; i<size_; ++i)
    {
        totNfaces += cells[faceCellsFoam[i]].nFaces();
        cellFacesStart[i+1] = totNfaces;
    }

    if(!cellFacesStart_) cellFacesStart_ = new deviceField<label>(size_+1, cellFacesStart.cdata());

    labelList cellFaces(totNfaces, -1);
    labelList faceColoring(totNfaces, -1);

    label faceIterator = 0;
    forAll(faceCellsFoam, i)
    {
        const label celli = faceCellsFoam[i];

        for (const label facei : cells[celli])
        {
            cellFaces[faceIterator] = facei;

            label position = -1;
            for(label j=0; j<faceIterator; ++j)
            {
                if(cellFaces[j] == facei)
                {
                    position = j;
                    break;
                }
            }

            if(position != -1)
            {
                faceColoring[faceIterator] = faceColoring[position];
            }
            else
            {
                faceColoring[faceIterator] = i;
            }

            ++faceIterator;
        }
    }

    if(!cellFaces_) cellFaces_ = new deviceField<label>(totNfaces, cellFaces.cdata());
    if(!faceColoring_) faceColoring_ = new deviceField<label>(totNfaces, faceColoring.cdata());

}

// * * * * * * * * * * * * * Non-member functions  * * * * * * * * * * * //

// * * * * * * * * * * * * * Explicit instantiations  * * * * * * * * * * * //

// ************************************************************************* //

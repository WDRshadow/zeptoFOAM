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

#include "deviceBoundaryMesh.H"

// * * * * * * * * * * * * * * * Constructors  * * * * * * * * * * * * * * * //

// Constructor of the container for the geometric description of the boundary patches
Foam::deviceBoundaryMesh::deviceBoundaryMesh( fvMesh& mesh ):
    mesh_(mesh),
    patches_(0)
{
    label numPatches = this->mesh_.boundaryMesh().names().size();

    // Allocate memory
    this->patches_.resize( numPatches );

    // Initialization loop for the boundary patches
    for ( int patch_id = 0; patch_id < numPatches; patch_id++ )
    {
        if (isA<processorFvPatch>(this->mesh_.boundary()[patch_id]))
        {
            //int myp = refCast<const processorFvPatch>(this->mesh_.boundary()[patch_id]).myProcNo();
            //int neighb = refCast<const processorFvPatch>(this->mesh_.boundary()[patch_id]).neighbProcNo();
            this->patches_.set(patch_id, new deviceProcessorPatch
            (
                this->mesh_.boundaryMesh().names()[patch_id],
                this->mesh_.boundaryMesh().types()[patch_id],
                patch_id,
                this->mesh_.boundaryMesh().patchRanges()[patch_id].begin_value(),
                this->mesh_.boundaryMesh().patchRanges()[patch_id].end_value(),
                refCast<const processorFvPatch>(this->mesh_.boundary()[patch_id])
                //myp,
                //neighb
            ));
        }
        else
        {
            this->patches_.set(patch_id, new devicePatch
            (
                this->mesh_.boundaryMesh().names()[patch_id],
                this->mesh_.boundaryMesh().types()[patch_id],
                patch_id,
                this->mesh_.boundaryMesh().patchRanges()[patch_id].begin_value(),
                this->mesh_.boundaryMesh().patchRanges()[patch_id].end_value()
            ));
        }

    }

}

// Default destructor
Foam::deviceBoundaryMesh::~deviceBoundaryMesh()
{
    this->patches_.resize(0);
}

// * * * * * * * * * * * * * Public Member Functions  * * * * * * * * * * * //

// operator [] used to return a reference to the single boundary patch
const Foam::devicePatch& Foam::deviceBoundaryMesh::operator[]( label patch_id ) const
{
    if ( patch_id < 0 || patch_id >= this->patches_.size() )
    {
        FatalErrorInFunction << "ERROR: requested boundary patch (" << (patch_id + 1) <<
                                ") is out of bounds (" << patches_.size() <<
                                ").\n" << abort(FatalError);
    }

    return this->patches_[patch_id];
}

// * * * * * * * * * * * * * Private Member Functions  * * * * * * * * * * * //

// * * * * * * * * * * * * * Non-member functions  * * * * * * * * * * * //

// * * * * * * * * * * * * * Explicit instantiations  * * * * * * * * * * * //

// ************************************************************************* //

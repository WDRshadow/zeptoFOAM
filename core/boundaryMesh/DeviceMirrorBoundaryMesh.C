/*---------------------------------------------------------------------------*\
  =========                 |
  \\      /  F ield         | OpenFOAM: The Open Source CFD Toolbox
   \\    /   O peration     |
    \\  /    A nd           | www.openfoam.com
     \\/     M anipulation  |
-------------------------------------------------------------------------------
    Copyright (C) 2011-2016 OpenFOAM Foundation
    Copyright (C) 2017-2022 OpenCFD Ltd.
    Copyright (C) 2022-2023 CINECA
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

#include "DeviceMirrorBoundaryMesh.H"

// * * * * * * * * * * * * * * * Constructors  * * * * * * * * * * * * * * * //

// Constructor of the container for the geometric description of the boundary patches
Foam::DeviceMirrorBoundaryMesh::DeviceMirrorBoundaryMesh( fvMesh& mesh ):
    mesh_(mesh),
    boundaryPatches_(0)
{
    label numPatches = this->mesh_.boundaryMesh().names().size();

    // Allocate memory
    this->boundaryPatches_.resize(numPatches);

    // Initialization loop for the boundary patches
    for ( int patch_id = 0; patch_id < numPatches; patch_id++ )
    {
        this->boundaryPatches_[patch_id].initialize
        (
            this->mesh_.boundaryMesh().names()[patch_id],
            this->mesh_.boundaryMesh().types()[patch_id],
            this->mesh_.boundaryMesh().patchRanges()[patch_id].begin_value(),
            this->mesh_.boundaryMesh().patchRanges()[patch_id].end_value()
        );
    };
};

// Default destructor
Foam::DeviceMirrorBoundaryMesh::~DeviceMirrorBoundaryMesh()
{
    this->boundaryPatches_.resize(0);
};

// * * * * * * * * * * * * * Public Member Functions  * * * * * * * * * * * //

// operator [] used to return a reference to the single boundary patch
const Foam::DeviceMirrorBoundaryMeshPatch& Foam::DeviceMirrorBoundaryMesh::operator[]( label patch_id ) const
{
    if ( patch_id < 0 || patch_id >= this->boundaryPatches_.size() )
    {
        FatalErrorInFunction << "ERROR: requested boundary patch (" << (patch_id + 1) <<
                                ") is out of bounds (" << boundaryPatches_.size() <<
                                ").\n" << abort(FatalError);
    }
    return this->boundaryPatches_[patch_id];
};

// * * * * * * * * * * * * * Private Member Functions  * * * * * * * * * * * //

// * * * * * * * * * * * * * Non-member functions  * * * * * * * * * * * //

// * * * * * * * * * * * * * Explicit instantiations  * * * * * * * * * * * //

// ************************************************************************* //
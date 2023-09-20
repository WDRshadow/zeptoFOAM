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

#include "DeviceMirrorBoundaryField.H"

// * * * * * * * * * * * * * * * Constructors  * * * * * * * * * * * * * * * //

// Default empty constructor
template <class MemPool, typename T>
Foam::DeviceMirrorBoundaryField<MemPool, T>::DeviceMirrorBoundaryField
(
):
    boundaryPatches_(0),
    offsets_(0)
{}

// Constructor from input file
template <class MemPool, typename T>
Foam::DeviceMirrorBoundaryField<MemPool, T>::DeviceMirrorBoundaryField
(
    DeviceMirrorBoundaryMesh& boundaryMesh
):
    boundaryPatches_(0),
    offsets_(0)
{
    label numPatches = boundaryMesh.size();

    // Allocate memory
    boundaryPatches_.resize( numPatches );
    offsets_.resize(numPatches + 1);

    // Initialization loop for the boundary patches
    offsets_[0] = 0;
    for ( int patch_id = 0; patch_id < numPatches; patch_id++ )
    {
        this->boundaryPatches_[patch_id] = new DeviceMirrorBoundaryFieldPatch<MemPool, T>( &boundaryMesh[patch_id], patch_id );
        offsets_[patch_id+1] = offsets_[patch_id] + boundaryPatches_[patch_id].size();
    }
}

// Destructor for the class
template <class MemPool, typename T>
Foam::DeviceMirrorBoundaryField<MemPool, T>::~DeviceMirrorBoundaryField()
{
    boundaryPatches_.resize(0);
}

// * * * * * * * * * * * *  Public Member Functions * * * * * * * * * * * *  //

// * * * * * * * * * * * * Private Member Functions  * * * * * * * * * * * * //

// * * * * * * * * * * * * * Non-member functions  * * * * * * * * * * * * * //

// * * * * * * * * * * * *  Explicit instantiations * * * * * * * * * * * *  //

// ************************************************************************* //
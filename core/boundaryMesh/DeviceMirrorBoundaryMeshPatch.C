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

#include "DeviceMirrorBoundaryMeshPatch.H"

// * * * * * * * * * * * * * * * Constructors  * * * * * * * * * * * * * * * //

// Constructor for the class (empty)
Foam::DeviceMirrorBoundaryMeshPatch::DeviceMirrorBoundaryMeshPatch():
    name_ ("uninitialized"),
    type_ ("unknown"),
    begin_(0),
    end_  (0),
    size_ (0)
{
    return;
};

// Default destructor for the class
Foam::DeviceMirrorBoundaryMeshPatch::~DeviceMirrorBoundaryMeshPatch()
{
    name_  = "uninitialized";
    type_  = "unknown";
    begin_ = 0;
    end_   = 0;
    size_  = 0;
    return;
};

// * * * * * * * * * * * * * Public Member Functions  * * * * * * * * * * * //

// Initialize a boundary patch
void Foam::DeviceMirrorBoundaryMeshPatch::initialize
(
    const word& name,
    const word& type,
    label       begin,
    label       end
)
{
    this->name_  = name;
    this->type_  = type;
    this->begin_ = begin;
    this->end_   = end;
    this->size_  = this->end_ - this->begin_ + 1;
    return;
};

// * * * * * * * * * * * * * Private Member Functions  * * * * * * * * * * * //

// * * * * * * * * * * * * * Non-member functions  * * * * * * * * * * * //

// * * * * * * * * * * * * * Explicit instantiations  * * * * * * * * * * * //

// ************************************************************************* //
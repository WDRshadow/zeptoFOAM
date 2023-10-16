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

#include "deviceBoundaryMeshPatch.H"

// * * * * * * * * * * * * * * * Constructors  * * * * * * * * * * * * * * * //

// Default constructor for the class (empty)
Foam::deviceBoundaryMeshPatch::deviceBoundaryMeshPatch():
    name_ ("uninitialized"),
    type_ ("unknown"),
    begin_(0),
    end_  (0),
    size_ (0)
{};

// Constructor for the class
Foam::deviceBoundaryMeshPatch::deviceBoundaryMeshPatch
(
    const word& name,
    const word& type,
    label       begin,
    label       end
):
    name_ (name),
    type_ (type),
    begin_(begin),
    end_  (end),
    size_ (end-begin+1)
{};


// Default destructor for the class
Foam::deviceBoundaryMeshPatch::~deviceBoundaryMeshPatch()
{
    name_  = "uninitialized";
    type_  = "unknown";
    begin_ = 0;
    end_   = 0;
    size_  = 0;
};

// * * * * * * * * * * * * * Public Member Functions  * * * * * * * * * * * //

// * * * * * * * * * * * * * Private Member Functions  * * * * * * * * * * * //

// * * * * * * * * * * * * * Non-member functions  * * * * * * * * * * * //

// * * * * * * * * * * * * * Explicit instantiations  * * * * * * * * * * * //

// ************************************************************************* //
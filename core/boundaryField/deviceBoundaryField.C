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

#include "deviceBoundaryField.H"

// * * * * * * * * * * * * * * * Constructors  * * * * * * * * * * * * * * * //

// Default empty constructor
template <template<class> class deviceField, typename T>
Foam::deviceBoundaryField<deviceField, T>::deviceBoundaryField
(
):
    boundaryPatches_(0)
{}

// Constructor from input file
template <template<class> class deviceField, typename T>
Foam::deviceBoundaryField<deviceField, T>::deviceBoundaryField
(
    deviceBoundaryMesh& boundaryMesh
):
    boundaryPatches_(0)
{
    label numPatches = boundaryMesh.size();

    // Allocate memory
    boundaryPatches_.resize( numPatches );

    // Initialization loop for the boundary patches
    for ( int patch_id = 0; patch_id < numPatches; patch_id++ )
    {
        this->boundaryPatches_[patch_id].init( boundaryMesh[patch_id], "", patch_id, "" );
    }
}

// Destructor for the class
template <template<class> class deviceField, typename T>
Foam::deviceBoundaryField<deviceField, T>::~deviceBoundaryField()
{
    boundaryPatches_.resize(0);
}

// * * * * * * * * * * * *  Public Member Functions * * * * * * * * * * * *  //

// * * * * * * * * * * * * Private Member Functions  * * * * * * * * * * * * //

// * * * * * * * * * * * * * Non-member functions  * * * * * * * * * * * * * //

// * * * * * * * * * * * *  Explicit instantiations * * * * * * * * * * * *  //

// template class Foam::deviceBoundaryField<Foam::cpuMemoryPool, Foam::label>;
// template class Foam::deviceBoundaryField<Foam::cpuMemoryPool, Foam::scalar>;
// template class Foam::deviceBoundaryField<Foam::cpuMemoryPool, Foam::vector>;

// #ifdef have_cuda
// template class Foam::deviceBoundaryField<Foam::cudaMemoryPool, Foam::label>;
// template class Foam::deviceBoundaryField<Foam::cudaMemoryPool, Foam::scalar>;
// template class Foam::deviceBoundaryField<Foam::cudaMemoryPool, Foam::vector>;
// #endif

template class Foam::deviceBoundaryField<Foam::deviceField, Foam::label>;
template class Foam::deviceBoundaryField<Foam::deviceField, Foam::scalar>;
template class Foam::deviceBoundaryField<Foam::deviceField, Foam::vector>;

// ************************************************************************* //
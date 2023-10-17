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
#include "GeometricBoundaryField.H"
#include "volMesh.H"
#include "surfaceMesh.H"
#include "fvPatchField.H"
#include "fvsPatchField.H"

// * * * * * * * * * * * * * * * Constructors  * * * * * * * * * * * * * * * //

// Default empty constructor
template <template<class> class deviceField, typename T, class boundarySrcField>
Foam::deviceBoundaryField<deviceField, T, boundarySrcField>::deviceBoundaryField
(
):
    boundaryPatches_(0)
{}

// Constructor from mesh only
template <template<class> class deviceField, typename T, class boundarySrcField>
Foam::deviceBoundaryField<deviceField, T, boundarySrcField>::deviceBoundaryField
(
    const word&               fieldName,
          deviceBoundaryMesh& boundaryMesh
):
    boundaryPatches_(0)
{
    label numPatches = boundaryMesh.size();

    // Allocate memory
    boundaryPatches_.resize( numPatches );

    // Initialization loop for the boundary patches
    word type = "";
    for ( int patch_id = 0; patch_id < numPatches; patch_id++ )
    {
        if (boundaryMesh[patch_id].type() == "empty")
            type = "empty";
        else
            type = "calculated";
        this->boundaryPatches_[patch_id] = deviceBoundaryFieldPatch<deviceField, T>
        (
            boundaryMesh[patch_id],
            fieldName,
            patch_id,
            type
        );
    }
}

// Constructor from OpenFOAM field
template <template<class> class deviceField, typename T, class boundarySrcField>
Foam::deviceBoundaryField<deviceField, T, boundarySrcField>::deviceBoundaryField
(
    const word&               fieldName,
          deviceBoundaryMesh& boundaryMesh,
          boundarySrcField&   boundaryField
):
    boundaryPatches_(0)
{
    label numPatches = boundaryMesh.size();

    // Allocate memory
    boundaryPatches_.resize( numPatches );

    // Initialization loop for the boundary patches
    for ( int patch_id = 0; patch_id < numPatches; patch_id++ )
    {
        this->boundaryPatches_[patch_id] = deviceBoundaryFieldPatch<deviceField, T>
        (
            boundaryMesh[patch_id],
            fieldName,
            patch_id,
            boundaryField[patch_id].type(),
            (T*) boundaryField[patch_id].data()
        );
    }
}

// Constructor from reference value
template <template<class> class deviceField, typename T, class boundarySrcField>
Foam::deviceBoundaryField<deviceField, T, boundarySrcField>::deviceBoundaryField
(
    const word&                 fieldName,
            deviceBoundaryMesh& boundaryMesh,
            T                   value
):
    boundaryPatches_(0)
{
    label numPatches = boundaryMesh.size();

    // Allocate memory
    boundaryPatches_.resize( numPatches );

    // Initialization loop for the boundary patches
    word type = "";
    for ( int patch_id = 0; patch_id < numPatches; patch_id++ )
    {
        if (boundaryMesh[patch_id].type() == "empty")
            type = "empty";
        else
            type = "calculated";
        this->boundaryPatches_[patch_id] = deviceBoundaryFieldPatch<deviceField, T>
        (
            boundaryMesh[patch_id],
            fieldName,
            patch_id,
            type,
            value
        );
    }
}

// Destructor for the class
template <template<class> class deviceField, typename T, class boundarySrcField>
Foam::deviceBoundaryField<deviceField, T, boundarySrcField>::~deviceBoundaryField()
{
    boundaryPatches_.resize(0);
}

// * * * * * * * * * * * *  Public Member Functions * * * * * * * * * * * *  //

// For each patch, copies boundary patch data from source pointer
template <template<class> class deviceField, typename T, class boundarySrcField>
void Foam::deviceBoundaryField<deviceField, T, boundarySrcField>::copyIn()
{
    for ( int patch_id = 0; patch_id < this->boundaryPatches_.size(); patch_id++ )
    {
        if (this->boundaryPatches_[patch_id].boundaryValues().srcData() != nullptr)
        {
            this->boundaryPatches_[patch_id].copyIn();
        }
    }
    return;
}

// For each patch, copies boundary patch data into source pointer
template <template<class> class deviceField, typename T, class boundarySrcField>
void Foam::deviceBoundaryField<deviceField, T, boundarySrcField>::copyOut()
{
    for ( int patch_id = 0; patch_id < this->boundaryPatches_.size(); patch_id++ )
    {
        if (this->boundaryPatches_[patch_id].boundaryValues().srcData() != nullptr)
        {
            this->boundaryPatches_[patch_id].copyOut();
        }
    }
    return;
}

// * * * * * * * * * * * * Private Member Functions  * * * * * * * * * * * * //

// * * * * * * * * * * * * * Non-member functions  * * * * * * * * * * * * * //

// * * * * * * * * * * * *  Explicit instantiations * * * * * * * * * * * *  //

#define devSurfGeomBdryField(Type) Foam::GeometricBoundaryField<Type, Foam::fvPatchField, Foam::volMesh>
#define devVolGeomBdryField(Type)  Foam::GeometricBoundaryField<Type, Foam::fvsPatchField, Foam::surfaceMesh>

// Instantiate explicitly for all data types
#define makeDeviceBoundaryField(Field, bdryField)                                           \
    template class Foam::deviceBoundaryField<Field, Foam::label,  bdryField(Foam::label)>;  \
    template class Foam::deviceBoundaryField<Field, Foam::scalar, bdryField(Foam::scalar)>; \
    template class Foam::deviceBoundaryField<Field, Foam::vector, bdryField(Foam::vector)>; \

makeDeviceBoundaryField(Foam::cpuField, devVolGeomBdryField)
makeDeviceBoundaryField(Foam::cpuField, devSurfGeomBdryField)

#ifdef have_cuda
makeDeviceBoundaryField(Foam::cudaField, devVolGeomBdryField)
makeDeviceBoundaryField(Foam::cudaField, devSurfGeomBdryField)
#endif

// ************************************************************************* //
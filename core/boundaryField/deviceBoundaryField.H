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

Class
    class deviceBoundaryField

Description
    Object used as a container of all the data needed to enforce the
    boundary conditions of a specific field.

SourceFiles
    deviceBoundaryFieldPatch.H
    deviceBoundaryField.H
    deviceBoundaryField.C
*/

#include "deviceBoundaryMesh.H"
#include "deviceBoundaryFieldPatch.H"
#include "dataTypes.H"

#ifndef device_Mirror_Boundary_Field_H
#define device_Mirror_Boundary_Field_H

namespace Foam
{


/*---------------------------------------------------------------------------*\
                  Class deviceBoundaryField Declaration
\*---------------------------------------------------------------------------*/

template <template<class> class deviceField, typename T, class boundarySrcField>
class deviceBoundaryField
{

private:

    // List of boundary patches
    List<deviceBoundaryFieldPatch<deviceField, T>> boundaryPatches_;

public:

    // Default empty constructor
    deviceBoundaryField();

    // Constructor from mesh only
    deviceBoundaryField
    (
        const word&               fieldName,
              deviceBoundaryMesh& boundaryMesh
    );

    // Constructor from OpenFOAM field
    deviceBoundaryField
    (
        const word&               fieldName,
              deviceBoundaryMesh& boundaryMesh,
              boundarySrcField&   boundaryField
    );

    // Constructor from reference value
    deviceBoundaryField
    (
        const word&               fieldName,
              deviceBoundaryMesh& boundaryMesh,
              T                   value
    );

    // Destructor for the class
    ~deviceBoundaryField();

    // Destructor for the class
    label numPatches() const { return boundaryPatches_.size(); };

    // Get the nested patch definition
    deviceBoundaryFieldPatch<deviceField, T>& operator[]( label patch_id ) { return boundaryPatches_[patch_id]; };

    // For each patch, copies boundary patch data from source pointer
    void copyIn();

    // For each patch, copies boundary patch data into source pointer
    void copyOut();

};

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

} // End namespace Foam

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

#endif

// ************************************************************************* //

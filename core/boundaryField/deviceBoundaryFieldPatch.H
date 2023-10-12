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
    class deviceBoundaryFieldPatch

Description
    An object used to update the boundary conditions of a field.

SourceFiles
    deviceBoundaryFieldPatch.H
    deviceBoundaryFieldPatch.C

*/

#include "deviceBoundaryMeshPatch.H"
// #ifdef have_cuda
// #include "cudaField.H"
// #endif
// #include "cpuField.H"
#include "deviceField.H"

namespace Foam
{

#ifndef device_Mirror_Boundary_Field_Patch_H
#define device_Mirror_Boundary_Field_Patch_H

/*---------------------------------------------------------------------------*\
              Class deviceBoundaryFieldPatch Declaration
\*---------------------------------------------------------------------------*/

static word BCdata_n = "BC data";

template <template<class> class deviceField, typename T>
class deviceBoundaryFieldPatch
{

private:

    // Pointer to the geometric description of the patch
    // It has to be a pointer, in this way it can change if the boundary geometry changes
    deviceBoundaryMeshPatch* boundaryMeshPatch_;

    // Patch index
    label patchIdx_;

    // Name of the field
    word fieldName_;

    // Name of the boundary patch
    word patchName_;

    // Name of the boundary condition
    word name_;

    // Type of the boundary condition
    word bcType_;

    // Number of field components
    label nComp_;

    // Type of boundary conditions
    deviceField<T> boundaryValues_;

public:

    // Default constructor for the class
    deviceBoundaryFieldPatch();

    // Construct a specific field boundary definition by explicitly passing all the needed data.
    deviceBoundaryFieldPatch
    (
        const deviceBoundaryMeshPatch& boundaryPatch,
        const word&                    fieldName,
              label                    patchIdx,
        const word&                    type
    );

    // Initialize a field boundary patch. This constructor assumes that the boundary condition does not need internal states.
    deviceBoundaryFieldPatch
    (
        const deviceBoundaryMeshPatch* boundaryPatch,
              label                    patchIdx
    );

    // Default destructor for the class
    ~deviceBoundaryFieldPatch();

    // Initialize / update a field boundary patch after creation.
    void init
    (
        const deviceBoundaryMeshPatch& boundaryPatch,
        const word&                    fieldName,
              label                    patchIdx,
        const word&                    type
    );

    // Get the pointer to the data needed to enforce the boundary condition
    const deviceField<T> boundaryValues() const { return boundaryValues_; };

    // Returns the number of components in the field where to apply the boundary conditions
    label nComp() const { return nComp_; };

    // Name of the field
    const word& fieldName() const { return fieldName_; }

    // Name of the boundary patch
    const word& patchName() const { return patchName_; }

    // Name of the boundary condition
    const word& name() const { return name_; }

    // A Mesh Boundary Patch object that allows to access the geometrical description of the boundary condition
    const deviceBoundaryMeshPatch& boundaryMeshPatch() const { return *boundaryMeshPatch_; }

    // Return the type of the boundary conditions.
    const word& bcType() const { return bcType_; };

};

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

} // End namespace Foam

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

#endif

// ************************************************************************* //

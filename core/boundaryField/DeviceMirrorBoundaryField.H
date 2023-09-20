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

Class
    class DeviceMirrorBoundaryField

Description
    Object used as a container of all the data needed to enforce the
    boundary conditions of a specific field.

SourceFiles
    DeviceMirrorBoundaryFieldPatch.H
    DeviceMirrorBoundaryField.H
    DeviceMirrorBoundaryField.C
*/

#include "DeviceMirrorBoundaryMesh.H"
#include "DeviceMirrorBoundaryFieldPatch.H"
#include "dataTypes.H"

namespace Foam
{

#ifndef Device_Mirror_Boundary_Field_H
#define Device_Mirror_Boundary_Field_H

/*---------------------------------------------------------------------------*\
                  Class DeviceMirrorBoundaryField Declaration
\*---------------------------------------------------------------------------*/

template <class MemPool, typename T>
class DeviceMirrorBoundaryField
{

private:

    // List of boundary patches
    List<DeviceMirrorBoundaryFieldPatch<MemPool, T>> boundaryPatches_;

     // Offset of the start points
    List<uint64> offsets_;

public:

    // Default empty constructor
    DeviceMirrorBoundaryField();

    // Constructor from input file
    DeviceMirrorBoundaryField
    (
        DeviceMirrorBoundaryMesh& boundaryMesh
    );

    // Destructor for the class
    ~DeviceMirrorBoundaryField();

    // Destructor for the class
    label numPatches() const { return boundaryPatches_.size(); };

    // Get the nested patch definition
    const DeviceMirrorBoundaryFieldPatch<MemPool, T>& operator[]( label patch_id ) const { return boundaryPatches_[patch_id]; };

    // This function returns the total memory needed by the class
    uint64 size() { return (uint64) offsets_[boundaryPatches_.size()]; };

};

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

} // End namespace Foam

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

#endif

// ************************************************************************* //

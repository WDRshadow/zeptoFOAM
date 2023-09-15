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
    class DeviceMirrorBoundaryMesh

Description
    Definition of the boundary patches for the mesh.
    This object contains the geometric description only.

SourceFiles
    DeviceMirrorBoundaryMesh.H
    DeviceMirrorBoundaryMesh.C
*/

#ifndef Mesh_Boundary_H
#define Mesh_Boundary_H

#include "DeviceMirrorBoundaryMeshPatch.H"
#include "fvMesh.H"

namespace Foam
{

/*---------------------------------------------------------------------------*\
                        Class DeviceMirrorBoundaryMesh Declaration
\*---------------------------------------------------------------------------*/

class DeviceMirrorBoundaryMesh
{

protected:

    // Reference to the mesh built by OpenFOAM
    fvMesh& mesh_;

    // Vector of boundary patches
    List<DeviceMirrorBoundaryMeshPatch> boundaryPatches_;

public:

    // Constructor of the container for the geometric description of the boundary patches
    DeviceMirrorBoundaryMesh( fvMesh& mesh );

    // Default destructor
    ~DeviceMirrorBoundaryMesh();

    // operator [] used to return a reference to the single boundary patch
    const DeviceMirrorBoundaryMeshPatch& operator[]( label patch_id ) const;

    // Number of boundary patches in the mesh
    label size() { return (label) boundaryPatches_.size(); };

};

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

} // End namespace Foam

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

#endif

// ************************************************************************* //

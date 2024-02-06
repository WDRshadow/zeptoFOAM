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
    class deviceBoundaryMesh

Description
    Definition of the boundary patches for the mesh.
    This object contains the geometric description only.

SourceFiles
    deviceBoundaryMesh.H
    deviceBoundaryMesh.C
*/

#ifndef device_Boundary_Mesh_H
#define device_Boundary_Mesh_H

#include "devicePatch.H"
#include "deviceProcessorPatch.H"
#include "processorFvPatch.H"
#include "fvMesh.H"

namespace Foam
{

/*---------------------------------------------------------------------------*\
                        Class deviceBoundaryMesh Declaration
\*---------------------------------------------------------------------------*/

class deviceBoundaryMesh
{

protected:

    // Reference to the mesh built by OpenFOAM
    fvMesh& mesh_;

    // List of boundary patches
    PtrList<devicePatch> patches_;

public:

    // Constructor of the container for the geometric description of the boundary patches
    deviceBoundaryMesh( fvMesh& mesh );

    // Default destructor
    ~deviceBoundaryMesh();

    // operator [] used to return a reference to the single boundary patch
    const devicePatch& operator[]( label patch_id ) const;

    // Number of boundary patches in the mesh
    label size() const
    {
        return static_cast<label>(patches_.size());
    };

};

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

} // End namespace Foam

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

#endif

// ************************************************************************* //

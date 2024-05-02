/*---------------------------------------------------------------------------*  =========                 |
  \      /  F ield         | OpenFOAM: The Open Source CFD Toolbox
   \    /   O peration     |
    \  /    A nd           | www.openfoam.com
     \/     M anipulation  |
-------------------------------------------------------------------------------
    Copyright (C) 2011-2017 OpenFOAM Foundation
    Copyright (C) 2016-2022 OpenCFD Ltd.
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
    cudaMeshExecutor

Description
    cuda visitor of the deviceMesh class

SourceFiles
    cudaMeshExecutor.H
    cudaMeshExecutor.cu
*/

#ifndef cuda_Mesh_Executor_H
#define cuda_Mesh_Executor_H

#include "deviceField.H"
#include "devicePatchField.H"

namespace Foam
{

// Forward Declarations
class deviceMesh;
template<typename Type> class deviceField;

class cudaMeshExecutor
{
public:

    cudaMeshExecutor() {};

    ~cudaMeshExecutor() {};

    //- Compute distance between face centre and owner cell centre (internal)
    void makeOwnerFaceDistInternal
    (
        const deviceMesh& mesh,
        deviceField<scalar>& iownerFaceDist
    ) const;

    //- Compute distance between face centre and owner cell centre (boundary)
    void makeOwnerFaceDistBoundary
    (
        const deviceMesh& mesh,
        devicePatchField<scalar>& pownerFaceDist
    ) const;

    //- Compute distance between face centre and neighbour cell centre
    void makeNeighFaceDist
    (
        const deviceMesh& mesh,
        deviceField<scalar>& neighFaceDist
    ) const;

    //- Compute distance between the centres of neighbouring cells
    void makeCellCentreDist
    (
        const deviceMesh& mesh,
        deviceField<scalar>& cellCentreDist
    ) const;

};

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

} // End namespace Foam

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

#endif

// ************************************************************************* //


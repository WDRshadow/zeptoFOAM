/*---------------------------------------------------------------------------*\
-------------------------------------------------------------------------------
    Copyright (C) 2023-2024 CINECA
    Copyright (C) 2011-2017,2022 OpenFOAM Foundation
    Copyright (C) 2016-2023 OpenCFD Ltd.
-------------------------------------------------------------------------------
License
    This file is part of zeptoFOAM.

    zeptoFOAM is free software: you can redistribute it and/or modify
    it under the terms of the GNU General Public License as published by
    the Free Software Foundation, either version 3 of the License, or
    (at your option) any later version.

    zeptoFOAM is distributed in the hope that it will be useful, but
    WITHOUT ANY WARRANTY; without even the implied warranty of MERCHANTABILITY
    or FITNESS FOR A PARTICULAR PURPOSE.  See the GNU General Public License
    for more details.

    You should have received a copy of the GNU General Public License
    along with zeptoFOAM.
    If not, see <http://www.gnu.org/licenses/>.

Class
    deviceMesh

Description
    This class is used to store and manage all the geometry-related entities in the simulation.

SourceFiles
    deviceMesh.H
    deviceMesh.C
*/

#ifndef device_Mesh_H
#define device_Mesh_H

#include "fvMesh.H"
#include "labelIOList.H"
#include "deviceBoundaryMesh.H"
#include "deviceField.H"
#include "fvPatchField.H"
#include "fvsPatchField.H"
#include "volMesh.H"
#include "surfaceMesh.H"
#include "deviceVolFieldsFwd.H"
#include "deviceSurfaceFieldsFwd.H"
#include "deviceSurfaceInterpolation.H"
#include "deviceMeshExecutor.H"


namespace Foam
{

/*---------------------------------------------------------------------------*\
                           Class deviceMesh Declaration
\*---------------------------------------------------------------------------*/

class deviceMesh:
     public deviceSurfaceInterpolation
{
  private:

    // Executor associated with deviceMesh. (CPU, GPU, openMP, etc.)
    static deviceMeshExecutor exec_;

    // Reference to the mesh built by OpenFOAM
    fvMesh& mesh_;

    // Boundary mesh object
    deviceBoundaryMesh boundaryMesh_;

    // Number of volume cells in the grid
    label nCells_;

    // Number of faces in the grid
    label nFaces_;

    // Number of internal faces in the grid
    label nInternalFaces_;

    // Number of faces in the grid minus number of internal faces in the grid
    label nBoundaryFaces_;

    // Array used for indirect access to the "owner" cell of a face.
    deviceField<label> owner_;

    // Array used for indirect access to the "neighbour" cell of a face.
    deviceField<label> neighbour_;

    // List of lists of all faces each cell is a neighbour of.
    // Requires losortStart for cell indexing
    mutable deviceField<label>* losort_;

    // Cells volumes
    mutable deviceField<scalar>*  VPtr_;

    // Face surface area
    mutable deviceVolVectorField*  CPtr_;

    // Face surface area
    mutable deviceSurfaceScalarField*  magSfPtr_;

    // Face centres
    mutable deviceSurfaceVectorField*  CfPtr_;

    // Face area vectors
    mutable deviceSurfaceVectorField* SfPtr_;

    // Distance between the cells centres of the owner and the cell centre of the neighbour
    mutable deviceField<scalar>* cellCentreDist_;

    // Distance between the cells centres of the owner and the face centres
    mutable deviceSurfaceScalarField* ownerFaceDist_;

    // Distance between the cells centres of the neighbour and the face centre
    mutable deviceField<scalar>* neighFaceDist_;

    // Map that indicates the boundary patch of the external faces
    mutable deviceField<label>* extFacesToPatch_;

    // Map that gives the face local index relatively to its boundary patch
    mutable deviceField<label>* globToLocFaceIdx_;

    // Concatenation of all cell faces of the patch adjacent cells
    mutable deviceField<label>* cellFaces_;

    // Start index of cell faces in cellFaces_
    mutable deviceField<label>* cellFacesStart_;

    // Indication of faceColoring read
    mutable bool faceColoringAvailablr_;


public:

    // Constructor of the class
    deviceMesh( fvMesh& mesh );

    // Destructor of the class (clear memory)
    ~deviceMesh();

    // This function returns a reference to the mesh built by OpenFOAM
    const fvMesh& openFoamMesh() const
    {
        return mesh_;
    };

    // This function returns a reference to the boundary mesh object
    const deviceBoundaryMesh& boundaryMesh() const
    {
        return boundaryMesh_;
    };

    // This function returns a pointer to the owners field
    const deviceField<label>& owner() const
    {
        return owner_;
    };

    // This function returns a pointer to the neighbours field
    const deviceField<label>& neighbour() const
    {
        return neighbour_;
    };

    // Make geometric data
    void makeLosort() const;

    void makeV() const;

    void makeSf() const;

    void makeMagSf() const;

    void makeC() const;

    void makeCf() const;

    // This function returns the list of lists of all faces each cell is a neighbour of.
    const deviceField<label>& losort() const
    {
        if (!losort_)
        {
            makeLosort();
        }

        return* losort_;
    };

    // This function returns a pointer to the cell volumes field
    const deviceField<scalar>& V() const
    {
        if (!VPtr_)
        {
            makeV();
        }

        return* VPtr_;
    };

    // This function returns a pointer to the cell centres field
    const deviceVolVectorField& C() const
    {
        if (!CPtr_)
        {
            makeC();
        }

        return *CPtr_;
    };

    // This function returns a pointer to the cell centres field
    const deviceSurfaceVectorField& Cf() const
    {
        if (!CfPtr_)
        {
            makeCf();
        }

        return *CfPtr_;
    };

    // This function returns a pointer to the face areas field
    const deviceSurfaceScalarField& magSf() const
    {
        if (!magSfPtr_)
        {
            makeMagSf();
        }

        return *magSfPtr_;
    };

    // This function returns a pointer to the face area vectors field
    const deviceSurfaceVectorField& Sf() const
    {
        if (!SfPtr_)
        {
            makeSf();
        }

        return *SfPtr_;
    };

    // This function returns a pointer to the distances between the cell centres of the two adjacent cells to a face
    const deviceField<scalar>& cellCentreDist() const
    {
        if (!cellCentreDist_)
        {
            makeCellCentreDist();
        }
        return *cellCentreDist_;
    };

    // This function returns a pointer to the distances between the cell centre of the owner cell and the face centres
    const deviceSurfaceScalarField& ownerFaceDist() const
    {
        if (!ownerFaceDist_)
        {
            makeOwnerFaceDist();
        }
        return *ownerFaceDist_;
    };

    // This function returns a pointer to the distances between the cell centre of the neighbour cell and the face centres
    const deviceField<scalar>& neighFaceDist() const
    {
        if (!neighFaceDist_)
        {
            makeNeighFaceDist();
        }
        return *neighFaceDist_;
    };

    // This function returns the number of faces in the grid
    const label& nFaces() const
    {
        return nFaces_;
    };

    // This function returns the number of cells in the grid
    const label& nCells() const
    {
        return nCells_;
    };

    // This function returns the number of internal faces in the grid
    const label& nInternalFaces() const
    {
        return nInternalFaces_;
    };

    // This function returns the number of boundary faces in the grid
    const label& nBoundaryFaces() const
    {
        return nBoundaryFaces_;
    };

    //- Read faceColoring from dictionary
    void loadFaceColoring() const;

    // Return the map that indicates the boundary patch of the external faces
    const deviceField<label>& extFacesToPatch() const;

    // Return map that gives the face local index relatively to its boundary patch
    const deviceField<label>& globToLocFaceIdx() const;

    // Return oncatenation of all cell faces of the patch adjacent cells
    const deviceField<label>& cellFaces() const;

    // Return start index of cell faces in cellFaces_
    const deviceField<label>& cellFacesStart() const;

  private:

    //- Compute distance between face centre and owner cell centre
    void makeOwnerFaceDist() const;

    //- Compute distance between face centre and neighbour cell centre
    void makeNeighFaceDist() const;

    //- Compute distance between the centres of neighbouring cells
    void makeCellCentreDist() const;

    //- Get compute the permutation maps from patch local face indeces to global
    void getFacesIndices() const;

    void getCellFaces() const;

    void getCellFacesStart() const;
};

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

} // End namespace Foam

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

#endif

// ************************************************************************* //

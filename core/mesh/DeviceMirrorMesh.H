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
    DeviceMirrorMesh

Description
    This class is used to store and manage all the geometry-related entities in the simulation.

SourceFiles
    DeviceMirrorMesh.H
    DeviceMirrorMesh.C
*/

#ifndef Device_Mirror_Mesh_H
#define Device_Mirror_Mesh_H

#include "fvMesh.H"
#include "MemoryPool.H"
#include "DeviceMirrorBoundaryMesh.H"

namespace Foam
{

// Estimates the memory occupancy of the mesh arrays in bytes
uint64 DeviceMirrorMeshSize( fvMesh& mesh );

#undef __CELLLOOPGRADIENT__ //#define
#undef __TEMPFLUXARRAY__ //#define

 // Names of the class arrays in the memory pool
static word cCentres_n = "Cell Centres";
static word cVolumes_n = "Cell Volumes";
static word fAreaVec_n = "Face Area Vectors";
static word fCentres_n = "Face Centres";
static word fSrfArea_n = "Face Area";
#ifdef __TEMPFLUXARRAY__
static word tempFlux_n = "Temporary face flux buffer";
#endif
static word ccDist_n   = "Owner Neighbour Dist";
static word ofDist_n   = "Owner Face Dist ";
static word nfDist_n   = "Neighbour Face Dist";
static word interp_n   = "Cell Interpolation Coeff";
static word owners_n   = "Face Owners";
static word neighs_n   = "Face Neighbours";
// Additional lists for cell loop gradient computation
#ifdef __CELLLOOPGRADIENT__
static word ownerList_n  = "Owner list";
static word ownerStart_n = "Owner start in list";
static word neighList_n  = "Neighbour list";
static word neighStart_n = "Neighbour start in list";
#endif

/*---------------------------------------------------------------------------*\
                           Class DeviceMirrorMesh Declaration
\*---------------------------------------------------------------------------*/

template <class MemPool>
class DeviceMirrorMesh
{
  private:

    // Reference to the mesh built by OpenFOAM
    fvMesh& mesh_;

    // Reference to the memory pool
    MemPool& pool_;

    // Boundary mesh object
    DeviceMirrorBoundaryMesh bdryMesh_;

    // Number of volume cells in the grid
    label nCells_;

    // Number of faces in the grid
    label nFaces_;

    // Number of internal faces in the grid
    // (the faces that are not on a boundary, which is equal to the number of
    // neighbouring cells since the faces on a boundary does not have neighbours)
    label nInternalFaces_;

    // Number of faces in the grid minus number of internal faces in the grid
    label nBoundaryFaces_;

    // Array used for indirect access to the "owner" cell of a face. Since
    // every face (internal and boundary) has owners its
    // dimension is equal to the number of faces
    label* owners_;

    // Array used for indirect access to the "neighbour" cell of a face. Since
    // only internal faces have neighbours its
    // dimension is equal to the number of internal faces
    label* neighs_;

    // Cells volumes, it is an array that contains the volume of each cell,
    // and its (nominal) dimension is equal to the number of cells in  the grid.
    scalar*  cVolumes_;

    // Cells centres, it is an array that contains the coordinates of the
    // centre of each cell.
    // Its (nominal) dimension is equal to the number of cells in  the grid
    // multiplied by the number of spatial dimensions, which is assumed to be
    // always 3.
    vector*  cCentres_;

    // Face surface area, it is an array that contains the area of the surface
    // of each face (internal and boundary) in the grid.
    // Its (nominal) dimension is equal to the number of faces in  the grid.
    scalar*  fSrfArea_;

    // Temporary buffer for fluxes and reconstructed values at cell faces
#ifdef __TEMPFLUXARRAY__
    scalar*  tempFlux_;
#endif

    // Face centres, it is an array that contains the coordinates of the
    // centre of each face (internal and boundary) in the grid.
    // Its (nominal) dimension is equal to the number of faces in the grid
    // multiplied by the number of spatial dimensions, which is assumed to be
    // always 3.
    vector*  fCentres_;

    // Face area vectors, it is an array that contains the normal vectors,
    // scaled by the area, each face (internal and boundary) in the grid.
    // Its (nominal) dimension is equal to the number of faces in the grid
    // multiplied by the number of spatial dimensions, which is assumed to be
    // always 3.
    vector*  fAreaVec_;

    // This array contains the distance between the cells centres of the owner
    // and the cell centre of the neighbour given a face.
    // Its (nominal) dimension is equal to the number of internal faces in the
    // grid since the neighbour is needed.
    scalar* ccDist_;

    // This array contains the distance between the cells centres of the owner
    // and the face centres.
    // Its (nominal) dimension is equal to the number of faces in the
    // grid since each face has an owner cell.
    scalar* ofDist_;

    // This array contains the distance between the cells centres of the
    // neighbour and the face centre
    // Its (nominal) dimension is equal to the number of internal faces in the
    // grid since the neighbour is needed.
    scalar* nfDist_;

    // This array contains the interpolation coefficient that allows to map
    // the cell values of the owner and neighbour cell to the face.
    // Its (nominal) dimension is equal to the number of internal faces in the
    // grid since the neighbour is needed.
    scalar* interp_;

    // Additional lists for cell loop gradient computation
#ifdef __CELLLOOPGRADIENT__
    label* ownerList_;
    label* neighList_;
    label* ownerStart_;
    label* neighStart_;
#endif

public:

    // Constructor of the class
    DeviceMirrorMesh( fvMesh& mesh, MemPool& pool );

    // Destructor of the class (clear memory)
    ~DeviceMirrorMesh();

    // This function returns a reference to the mesh built by OpenFOAM
    const fvMesh& openFoamMesh() const { return mesh_; };

    // This function returns a reference to the memory pool
    const MemPool& pool() const { return pool_; };

    // This function returns a reference to the boundary mesh object
    DeviceMirrorBoundaryMesh& boundaryMesh() { return bdryMesh_; };

    // This function returns a pointer to the array of the owners
    label const *  ownersId() const { return owners_; };

    // This function returns a pointer to the array of the neighbours
    label const * neighsId() const { return neighs_; };

    // This function returns a pointer to the array of the cell volumes
    scalar const * cVolumes() const { return cVolumes_; };

    // This function returns a pointer to the array of the cell centres
    vector const * cCentres() const { return cCentres_; };

    // This function returns a pointer to the array of the cell centres
    vector const * fCentres() const { return fCentres_; };

    // This function returns a pointer to the array of the face areas
    scalar const * fSrfArea() const { return fSrfArea_; };

    // This function returns a pointer to the array of the face area vectors
    vector const * fAreaVec() const { return fAreaVec_; };

    // This function returns a pointer to the array of the temporary face flux buffer
#ifdef __TEMPFLUXARRAY__
    scalar const * tempFlux() const { return tempFlux_; };
#endif

    // This function returns a pointer to the array of the distances between the cell centres of the two adjacent cells to a face
    scalar const * ccDist() const { return ccDist_; };

    // This function returns a pointer to the array of the distances between the cell centre of the owner cell and the face centres
    scalar const * ofDist() const { return ofDist_; };

    // This function returns a pointer to the array of the distances between the cell centre of the neighbour cell and the face centres
    scalar const * nfDist() const { return nfDist_; };

    // This function returns a pointer to the array of the interpolation coefficients that allow to interpolate the values of the owner and neighbour cells to the face
    scalar const * interp() const { return interp_; };

    // This function returns the number of faces in the grid
    const label& nFaces() const { return nFaces_; };

    // This function returns the number of cells in the grid
    const label& nCells() const { return nCells_; };

    // This function returns the number of internal faces in the grid
    const label& nInternalFaces() const { return nInternalFaces_; };

    // This function returns the number of boundary faces in the grid
    const label& nBoundaryFaces() const { return nBoundaryFaces_; };

    // Additional functions returning addresses to lists for cell loop gradient computation
#ifdef __CELLLOOPGRADIENT__
    label const * ownerList()     const { return ownerList_;     };
    label const * ownerStart()    const { return ownerStart_;    };
    label const * neighList()     const { return neighList_;     };
    label const * neighStart()    const { return neighStart_;    };
#endif

  private:

    // This function is used to update the values of the distances.
    void computeDistances();

    // This function computes lists for cell loops.
    void computeCellLoopLists();

};

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

} // End namespace Foam

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

#endif

// ************************************************************************* //

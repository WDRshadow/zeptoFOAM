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
#include "MemoryPool.H"
#include "deviceBoundaryMesh.H"
#include "deviceSurfaceInterpolation.H"

namespace Foam
{

// Estimates the memory occupancy of the mesh arrays in bytes
uint64 deviceMeshSize( fvMesh& mesh );

#undef __CELLLOOPGRADIENT__ //#define
#undef __TEMPFLUXARRAY__ //#define

/*---------------------------------------------------------------------------*\
                           Class deviceMesh Declaration
\*---------------------------------------------------------------------------*/

template <template<class> class deviceField>
class deviceMesh:
     public deviceSurfaceInterpolation<deviceField>
{
  private:

    // Reference to the mesh built by OpenFOAM
    fvMesh& mesh_;

    // Boundary mesh object
    deviceBoundaryMesh boundaryMesh_;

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
    deviceField<label> owner_;

    // Array used for indirect access to the "neighbour" cell of a face. Since
    // only internal faces have neighbours its
    // dimension is equal to the number of internal faces
    deviceField<label> neighbour_;

    // Cells volumes, it is an array that contains the volume of each cell,
    // and its (nominal) dimension is equal to the number of cells in  the grid.
    deviceField<scalar>  cellVolumes_;

    // Cells centres, it is an array that contains the coordinates of the
    // centre of each cell.
    // Its (nominal) dimension is equal to the number of cells in  the grid
    // multiplied by the number of spatial dimensions, which is assumed to be
    // always 3.
    deviceField<vector>  cellCentres_;

    // Face surface area, it is an array that contains the area of the surface
    // of each face (internal and boundary) in the grid.
    // Its (nominal) dimension is equal to the number of faces in  the grid.
    deviceField<scalar>  faceSurfArea_;

    // Temporary buffer for fluxes and reconstructed values at cell faces
#ifdef __TEMPFLUXARRAY__
    deviceField<scalar>  tempFluxes_;
#endif

    // Face centres, it is an array that contains the coordinates of the
    // centre of each face (internal and boundary) in the grid.
    // Its (nominal) dimension is equal to the number of faces in the grid
    // multiplied by the number of spatial dimensions, which is assumed to be
    // always 3.
    deviceField<vector>  faceCentres_;

    // Face area vectors, it is an array that contains the normal vectors,
    // scaled by the area, each face (internal and boundary) in the grid.
    // Its (nominal) dimension is equal to the number of faces in the grid
    // multiplied by the number of spatial dimensions, which is assumed to be
    // always 3.
    deviceField<vector>  faceAreaVectors_;

    // This array contains the distance between the cells centres of the owner
    // and the cell centre of the neighbour given a face.
    // Its (nominal) dimension is equal to the number of internal faces in the
    // grid since the neighbour is needed.
    deviceField<scalar> cellCentreDist_;

    // This array contains the distance between the cells centres of the owner
    // and the face centres.
    // Its (nominal) dimension is equal to the number of faces in the
    // grid since each face has an owner cell.
    deviceField<scalar> ownerFaceDist_;

    // This array contains the distance between the cells centres of the
    // neighbour and the face centre
    // Its (nominal) dimension is equal to the number of internal faces in the
    // grid since the neighbour is needed.
    deviceField<scalar> neighFaceDist_;

    // This array contains the interpolation coefficient that allows to map
    // the cell values of the owner and neighbour cell to the face.
    // Its (nominal) dimension is equal to the number of internal faces in the
    // grid since the neighbour is needed.
    deviceField<scalar> interpCoeffs_;

    // Additional lists for cell loop gradient computation
#ifdef __CELLLOOPGRADIENT__
    deviceField<label> ownerList_;
    deviceField<label> neighList_;
    deviceField<label> ownerStart_;
    deviceField<label> neighStart_;
#endif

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

    // This function returns a pointer to the array of the owners
    const deviceField<label>& owner() const
    {
	return owner_;
    };

    // This function returns a pointer to the array of the neighbours
    const deviceField<label>& neighbour() const
    {
	return neighbour_;
    };

    // This function returns a pointer to the array of the cell volumes
    const deviceField<scalar>& cellVolumes() const
    {
	return cellVolumes_;
    };

    // This function returns a pointer to the array of the cell centres
    const deviceField<vector>& cellCentres() const
    {
	return cellCentres_;
    };

    // This function returns a pointer to the array of the cell centres
    const deviceField<vector>& faceCentres() const
    {
	return faceCentres_;
    };

    // This function returns a pointer to the array of the face areas
    const deviceField<scalar>& faceSurfArea() const
    {
	return faceSurfArea_;
    };

    // This function returns a pointer to the array of the face area vectors
    const deviceField<vector>& faceAreaVectors() const
    {
	return faceAreaVectors_;
    };

    // This function returns a pointer to the array of the temporary face flux buffer
#ifdef __TEMPFLUXARRAY__
    const deviceField<scalar>& tempFluxes() const
    {
        return tempFluxes_;
    };
#endif

    // This function returns a pointer to the array of the distances between the cell centres of the two adjacent cells to a face
    const deviceField<scalar>& cellCentreDist() const
    {
	return cellCentreDist_;
    };

    // This function returns a pointer to the array of the distances between the cell centre of the owner cell and the face centres
    const deviceField<scalar>& ownerFaceDist() const
    {
        return ownerFaceDist_;
    };

    // This function returns a pointer to the array of the distances between the cell centre of the neighbour cell and the face centres
    const deviceField<scalar>& neighFaceDist() const
    {
        return neighFaceDist_;
    };

    // This function returns a pointer to the array of the interpolation coefficients that allow to interpolate the values of the owner and neighbour cells to the face
    const deviceField<scalar>& interpCoeffs() const
    {
        return interpCoeffs_;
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

    // Additional functions returning addresses to lists for cell loop gradient computation
#ifdef __CELLLOOPGRADIENT__
    const deviceField<label>& ownerList() const
    {
        return ownerList_;
    };

    const deviceField<label>& ownerStart() const
    {
        return ownerStart_;
    };

    const deviceField<label>& neighList() const
    {
        return neighList_;
    };

    const deviceField<label>& neighStart() const
    {
        return neighStart_;
    };
#endif

  private:

    /// This function is used to update the values of the distances and face areas.
    void computeDistancesAndFaceAreas();

    // This function computes lists for cell loops.
    void computeCellLoopLists();

};

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

} // End namespace Foam

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

#endif

// ************************************************************************* //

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

// // Forward declarations
template <template<class> class deviceField, typename T>
class deviceSurfaceField;
template <template<class> class deviceField, typename T>
class deviceVolumeField;

#undef __CELLLOOPGRADIENT__ //#define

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
    label nInternalFaces_;

    // Number of faces in the grid minus number of internal faces in the grid
    label nBoundaryFaces_;

    // Array used for indirect access to the "owner" cell of a face.
    deviceField<label> owner_;

    // Array used for indirect access to the "neighbour" cell of a face.
    deviceField<label> neighbour_;

    // Additional lists for cell loop gradient computation
#ifdef __CELLLOOPGRADIENT__
    deviceField<label> ownerList_;
    deviceField<label> neighList_;
    deviceField<label> ownerStart_;
    deviceField<label> neighStart_;
#endif

    // Cells volumes
    deviceField<scalar>  V_;

    // Cells volumes
    mutable deviceField<scalar>*  VPtr_;

    // Cells centres
    deviceField<vector>  C_;

    // Face surface area
    mutable deviceVolumeField<deviceField, vector>*  CPtr_;

    // Face surface area
    deviceField<scalar>  magSf_;

    // Face surface area
    mutable deviceSurfaceField<deviceField, scalar>*  magSfPtr_;

    // Face centres
    deviceField<vector>  Cf_;

    // Face centres
    mutable deviceSurfaceField<deviceField, vector>*  CfPtr_;

    // Face area vectors
    deviceField<vector>  Sf_;

    // Face area vectors
    mutable deviceSurfaceField<deviceField, vector>* SfPtr_;

    // Distance between the cells centres of the owner and the cell centre of the neighbour
    deviceField<scalar> cellCentreDist_;

    // Distance between the cells centres of the owner and the face centres
    deviceField<scalar> ownerFaceDist_;

    // Distance between the cells centres of the neighbour and the face centre
    deviceField<scalar> neighFaceDist_;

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
    void makeV() const;
    void makeSf() const;
    void makeMagSf() const;
    void makeC() const;
    void makeCf() const;

    // This function returns a pointer to the cell volumes field
    const deviceField<scalar>& V() const
    {
        return V_;
    };

    // This function returns a pointer to the cell volumes field
    const deviceField<scalar>& V__geom() const
    {
        if (!VPtr_)
        {
            makeV();
        }

        return* VPtr_;
    };

    // This function returns a pointer to the cell centres field
    const deviceField<vector>& C() const
    {
        return C_;
    };

    // This function returns a pointer to the cell centres field
    const deviceVolumeField<deviceField, vector>& C__geom() const
    {
        if (!CPtr_)
        {
            makeC();
        }

        return *CPtr_;
    };

    // This function returns a pointer to the cell centres field
    const deviceField<vector>& Cf() const
    {
        return Cf_;
    };

    // This function returns a pointer to the cell centres field
    const deviceSurfaceField<deviceField, vector>& Cf__geom() const
    {
        if (!CfPtr_)
        {
            makeCf();
        }

        return *CfPtr_;
    };

    // This function returns a pointer to the face areas field
    const deviceField<scalar>& magSf() const
    {
        return magSf_;
    };

    // This function returns a pointer to the face areas field
    const deviceSurfaceField<deviceField, scalar>& magSf__geom() const
    {
        if (!magSfPtr_)
        {
            makeMagSf();
        }

        return *magSfPtr_;
    };

    // This function returns a pointer to the face area vectors field
    const deviceField<vector>& Sf() const
    {
        return Sf_;
    };

    // This function returns a pointer to the face area vectors field
    const deviceSurfaceField<deviceField, vector>& Sf__geom() const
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
        return cellCentreDist_;
    };

    // This function returns a pointer to the distances between the cell centre of the owner cell and the face centres
    const deviceField<scalar>& ownerFaceDist() const
    {
        return ownerFaceDist_;
    };

    // This function returns a pointer to the distances between the cell centre of the neighbour cell and the face centres
    const deviceField<scalar>& neighFaceDist() const
    {
        return neighFaceDist_;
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

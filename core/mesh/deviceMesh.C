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

\*---------------------------------------------------------------------------*/

#include "deviceMesh.H"
#include "kernels.H"
#ifdef have_cuda
#include "cudaField.H"
#include "cudaMesh.cuh"
#else
#include "cpuField.H"
#include "cpuMesh.H"
#endif

// #include "fvCFD.H"

// * * * * * * * * * * * * * * * Constructors  * * * * * * * * * * * * * * * //

// Constructor of the class
template <template<class> class deviceField>
Foam::deviceMesh<deviceField>::deviceMesh( fvMesh& mesh ):
    mesh_(mesh),
    boundaryMesh_(mesh),
    nCells_(mesh.nCells()),
    nFaces_(mesh.nFaces()),
    nInternalFaces_(mesh.nInternalFaces()),
    nBoundaryFaces_(mesh.nFaces() - mesh.nInternalFaces()),
    cellVolumes_(mesh.nCells(), (scalar*) mesh.cellVolumes().cdata()),
    cellCentres_(mesh.nCells(), (vector*) mesh.cellCentres().cdata()),
    faceSurfArea_(mesh.nFaces(), nullptr), // (scalar*) mesh.magSf().cdata()),
#ifdef __TEMPFLUXARRAY__
    tempFluxes_(mesh.nFaces(), nullptr),
#endif
    faceCentres_(mesh.nFaces(), (vector*) mesh.faceCentres().cdata()),
    faceAreaVectors_(mesh.nFaces(), (vector*) mesh.faceAreas().cdata()),
    owner_(mesh.nFaces(), (label*)  mesh.owner().cdata()),
    neighbour_(mesh.nInternalFaces(), (label*)  mesh.neighbour().cdata()),
    cellCentreDist_(mesh.nInternalFaces(), nullptr),
    ownerFaceDist_(mesh.nFaces(), nullptr),
    neighFaceDist_(mesh.nInternalFaces(), nullptr),
#ifdef __CELLLOOPGRADIENT__
    ownerList_(mesh.nInternalFaces(), nullptr),
    ownerStart_((mesh.nCells() + 1), nullptr),
    neighList_(mesh.nInternalFaces(), nullptr),
    neighStart_((mesh.nCells() + 1), nullptr),
#endif
    interpCoeffs_(mesh.nFaces(), nullptr),
    deviceSurfaceInterpolation<deviceField>(*this)
{
/*----------------------------------------------------------------------------------------------------------------*\
        The reason calls to MemPool's template member functions requires the template keyword is given in
        ISO C++03 14.2/4:
            When the name of a member template specialization appears after . or -> in a postfix-expression,
            or after nested-name-specifier in a qualified-id, and the postfix-expression or qualified-id
            explicitly depends on a template-parameter (14.6.2), the member template name must be prefixed
            by the keyword template. Otherwise the name is assumed to name a non-template.
\*----------------------------------------------------------------------------------------------------------------*/

    // Compute distances used in the schemes
    computeDistancesAndFaceAreas();

    // Compute lists for cell loops
#if defined(__CELLLOOPGRADIENT__)
    computeCellLoopLists();
#endif

    return;
};

// Destructor of the class (clear memory)
template <template <class> class deviceField>
Foam::deviceMesh<deviceField>::~deviceMesh()
{

    return;
}

// * * * * * * * * * * * * * Public Member Functions  * * * * * * * * * * * //

// This function is used to update the values of the distances and face areas.
template <template <class> class deviceField>
void Foam::deviceMesh<deviceField>::computeDistancesAndFaceAreas()
{
    kernels::meshComputeDistances_internalCells
    (
        nInternalFaces_,
        owner_.cdata(),
        neighbour_.cdata(),
        (const double*) faceCentres_.cdata(),
        (const double*) cellCentres_.cdata(),
        cellCentreDist_.data(),
        ownerFaceDist_.data(),
        neighFaceDist_.data(),
        interpCoeffs_.data()
    );
    kernels::meshComputeFaceAreas_internalCells
    (
        nInternalFaces_,
        (const double*) faceAreaVectors_.cdata(),
        faceSurfArea_.data()
    );
    for (int patchId = 0; patchId < boundaryMesh_.size(); patchId++)
    {
        kernels::meshComputeDistances_boundaryCells
        (
            boundaryMesh_[patchId].begin(),
            boundaryMesh_[patchId].end(),
            owner_.cdata(),
            (const double*) faceCentres_.cdata(),
            (const double*) cellCentres_.cdata(),
            ownerFaceDist_.data()
        );
        kernels::meshComputeFaceAreas_boundaryCells
        (
            boundaryMesh_[patchId].begin(),
            boundaryMesh_[patchId].end(),
            (const double*) faceAreaVectors_.cdata(),
            faceSurfArea_.data()
        );
    }
    return;
};

// This function computes lists for cell loops.
template <template <class> class deviceField>
void Foam::deviceMesh<deviceField>::computeCellLoopLists()
{
#ifdef __CELLLOOPGRADIENT__
    /*
    kernels_[cpu_KERNELS]->LDUSYSComputeCellLoopLists
    (
    nCells_,
    nInternalFaces_,
    owner_,
    neighbour_,
    ownerList_,
    neighList_
    );
    kernels_[cpu_KERNELS]->LDUSYSComputeCellLoopStarts
    (
    nCells_,
    nInternalFaces_,
    owner_,
    neighbour_,
    ownerList_,
    neighList_,
    ownerStart_,
    neighStart_
    );
    */
#endif
    return;
};

// * * * * * * * * * * * * * Private Member Functions  * * * * * * * * * * * //

// * * * * * * * * * * * * * Explicit instantiations  * * * * * * * * * * * //

#ifdef have_cuda
template class Foam::deviceMesh<Foam::cudaField>;
#else
template class Foam::deviceMesh<Foam::cpuField>;
#endif

// * * * * * * * * * * * * * Non-member functions  * * * * * * * * * * * //

// Estimates the memory occupancy of the mesh arrays in bytes
uint64 Foam::deviceMeshSize( fvMesh& mesh )
{
    uint64 bytesOccupancy = 0;

    // cellCentres_ memory occupancy
    bytesOccupancy += mesh.nCells()*sizeof(vector);

    // cellVolumes_ memory occupancy
    bytesOccupancy += mesh.nCells()*sizeof(scalar);

    // faceCentres_ memory occupancy
    bytesOccupancy += mesh.nFaces()*sizeof(vector);

    // faceAreaVectors_ memory occupancy
    bytesOccupancy += mesh.nFaces()*sizeof(vector);

    // faceSurfArea_ memory occupancy
    bytesOccupancy += mesh.nFaces()*sizeof(scalar);

    // tempFluxes_ memory occupancy
#ifdef __TEMPFLUXARRAY__
    bytesOccupancy += mesh.nFaces()*sizeof(scalar);
#endif

    // cellCentreDist_ memory occupancy
    bytesOccupancy += mesh.nFaces()*sizeof(scalar);

    // ownerFaceDist_ memory occupancy
    bytesOccupancy += mesh.nFaces()*sizeof(scalar);

    // neighFaceDist_ memory occupancy
    bytesOccupancy += mesh.nInternalFaces()*sizeof(scalar);

    // interpCoeffs_ memory occupancy
    bytesOccupancy += mesh.nFaces()*sizeof(scalar);

    // owner_ memory occupancy
    bytesOccupancy += mesh.nFaces()*sizeof(label);

    // neighbour_ memory occupancy
    bytesOccupancy += mesh.nInternalFaces()*sizeof(label);

    // Additional lists for cell loop gradient computation
#ifdef __CELLLOOPGRADIENT__
    // ownerList_ memory occupancy
    bytesOccupancy +=  mesh.nInternalFaces()*sizeof(label);

    // ownerStart_ memory occupancy
    bytesOccupancy +=  (mesh.nCells()+1)*sizeof(label);

    // neighList_ memory occupancy
    bytesOccupancy +=  mesh.nInternalFaces()*sizeof(label);

    // neighStart_ memory occupancy
    bytesOccupancy +=  (mesh.nCells()+1)*sizeof(label);
#endif
    return bytesOccupancy;
}

// ************************************************************************* //

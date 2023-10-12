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
// #ifdef have_cuda
// #include "cudaField.H"
// #endif
// #include "cpuField.H"
#include "deviceField.H"
// #include "fvCFD.H"

// * * * * * * * * * * * * * * * Constructors  * * * * * * * * * * * * * * * //

// Constructor of the class
template <template<class> class deviceField>
Foam::deviceMesh<deviceField>::deviceMesh( fvMesh& mesh ):
    mesh_(mesh),
    bdryMesh_(mesh),
    nCells_(mesh.nCells()),
    nFaces_(mesh.nFaces()),
    nInternalFaces_(mesh.nInternalFaces()),
    nBoundaryFaces_(mesh.nFaces() - mesh.nInternalFaces()),
    cVolumes_(cVolumes_n, mesh.nCells(), (scalar*) mesh.cellVolumes().cdata()),
    cCentres_(cCentres_n, mesh.nCells(), (vector*) mesh.cellCentres().cdata()),
    fSrfArea_(fSrfArea_n, mesh.nFaces(), nullptr), // (scalar*) mesh.magSf().cdata()),
#ifdef __TEMPFLUXARRAY__
    tempFlux_(tempFlux_n,   mesh.nFaces(), nullptr),
#endif
    fCentres_(fCentres_n, mesh.nFaces(), (vector*) mesh.faceCentres().cdata()),
    fAreaVec_(fAreaVec_n, mesh.nFaces(), (vector*) mesh.faceAreas().cdata()),
    owners_(owners_n, mesh.nFaces(), (label*)  mesh.owner().cdata()),
    neighs_(neighs_n, mesh.nInternalFaces(), (label*)  mesh.neighbour().cdata()),
    ccDist_(ccDist_n, mesh.nFaces(), nullptr),
    ofDist_(ofDist_n, mesh.nFaces(), nullptr),
    nfDist_(nfDist_n, mesh.nInternalFaces(), nullptr),
#ifdef __CELLLOOPGRADIENT__
    ownerList_(ownerList_n, mesh.nInternalFaces(), nullptr),
    ownerStart_(ownerStart_n, (mesh.nCells()+1), nullptr),
    neighList_(neighList_n, mesh.nInternalFaces(), nullptr),
    neighStart_(neighStart_n, (mesh.nCells()+1), nullptr),
#endif
    interp_(interp_n, mesh.nFaces(), nullptr)
{
    // The reason calls to MemPool's template member functions requires the template keyword is given in
    // ISO C++03 14.2/4:
    //     When the name of a member template specialization appears after . or -> in a postfix-expression,
    //     or after nested-name-specifier in a qualified-id, and the postfix-expression or qualified-id
    //     explicitly depends on a template-parameter (14.6.2), the member template name must be prefixed
    //     by the keyword template. Otherwise the name is assumed to name a non-template.

    // Compute distances used in the schemes
    computeDistances();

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

// This function is used to update the values of the distances.
template <template <class> class deviceField>
void Foam::deviceMesh<deviceField>::computeDistances()
{
    /*
    kernels_[cpu_KERNELS]->MshComputeCCdistInternalCells
    (
    0,
    nInternalFaces_-1,
    3,
    nBoundaryFaces_,
    nCells_,
    nFaces_,
    owners_,
    neighs_,
    fCentres_,
    cCentres_,
    ccDist_,
    ofDist_,
    nfDist_,
    interp_
    );
    kernels_[cpu_KERNELS]->MshComputeCCdistBoundaryCells
    (
    nInternalFaces_,
    nFaces_-1,
    3,
    nInternalFaces_,
    nCells_,
    nFaces_,
    owners_,
    fCentres_,
    cCentres_,
    ofDist_
    );
    */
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
    owners_,
    neighs_,
    ownerList_,
    neighList_
    );
    kernels_[cpu_KERNELS]->LDUSYSComputeCellLoopStarts
    (
    nCells_,
    nInternalFaces_,
    owners_,
    neighs_,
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

// template class Foam::deviceMesh<Foam::cpuField>;
// #ifdef have_cuda
// template class Foam::deviceMesh<Foam::cudaField>;
// #endif
template class Foam::deviceMesh<Foam::deviceField>;

// * * * * * * * * * * * * * Non-member functions  * * * * * * * * * * * //

// Estimates the memory occupancy of the mesh arrays in bytes
uint64 Foam::deviceMeshSize( fvMesh& mesh )
{
    uint64 bytesOccupancy = 0;

    // cCentres_ memory occupancy
    bytesOccupancy += mesh.nCells()*sizeof(vector);

    // cVolumes_ memory occupancy
    bytesOccupancy += mesh.nCells()*sizeof(scalar);

    // fCentres_ memory occupancy
    bytesOccupancy += mesh.nFaces()*sizeof(vector);

    // fAreaVec_ memory occupancy
    bytesOccupancy += mesh.nFaces()*sizeof(vector);

    // fSrfArea_ memory occupancy
    bytesOccupancy += mesh.nFaces()*sizeof(scalar);

    // tempFlux_ memory occupancy
#ifdef __TEMPFLUXARRAY__
    bytesOccupancy += mesh.nFaces()*sizeof(scalar);
#endif

    // ccDist_ memory occupancy
    bytesOccupancy += mesh.nFaces()*sizeof(scalar);

    // ofDist_ memory occupancy
    bytesOccupancy += mesh.nFaces()*sizeof(scalar);

    // nfDist_ memory occupancy
    bytesOccupancy += mesh.nInternalFaces()*sizeof(scalar);

    // interp_ memory occupancy
    bytesOccupancy += mesh.nFaces()*sizeof(scalar);

    // owners_ memory occupancy
    bytesOccupancy += mesh.nFaces()*sizeof(label);

    // neighs_ memory occupancy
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

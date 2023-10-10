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
#include "cpuMemoryPool.H"
#include "cudaMemoryPool.H"
// #include "fvCFD.H"

// * * * * * * * * * * * * * * * Constructors  * * * * * * * * * * * * * * * //

// Constructor of the class
template <class MemPool>
Foam::deviceMesh<MemPool>::deviceMesh( fvMesh& mesh ):
    mesh_(mesh),
    bdryMesh_(mesh),
    nCells_(0),
    nFaces_(0),
    nInternalFaces_(0),
    nBoundaryFaces_(0),
    cVolumes_  (nullptr),
    cCentres_  (nullptr),
    fSrfArea_  (nullptr),
#ifdef __TEMPFLUXARRAY__
    tempFlux_  (nullptr),
#endif
    fCentres_  (nullptr),
    fAreaVec_  (nullptr),
    owners_    (nullptr),
    neighs_    (nullptr),
    ccDist_    (nullptr),
    ofDist_    (nullptr),
    nfDist_    (nullptr),
#ifdef __CELLLOOPGRADIENT__
    interp_    (nullptr),
    ownerList_ (nullptr),
    ownerStart_(nullptr),
    neighList_ (nullptr),
    neighStart_(nullptr),
#else
    interp_  (nullptr)
#endif
{

    // Assign the dimension of the geometry
    this->nCells_         = this->mesh_.nCells();
    this->nFaces_         = this->mesh_.nFaces();
    this->nInternalFaces_ = this->mesh_.nInternalFaces();
    this->nBoundaryFaces_ = this->nFaces_ - this->nInternalFaces_;

    // The reason calls to MemPool's template member functions requires the template keyword is given in
    // ISO C++03 14.2/4:
    //     When the name of a member template specialization appears after . or -> in a postfix-expression,
    //     or after nested-name-specifier in a qualified-id, and the postfix-expression or qualified-id
    //     explicitly depends on a template-parameter (14.6.2), the member template name must be prefixed
    //     by the keyword template. Otherwise the name is assumed to name a non-template.

    // Push cCentres_ to memory pool:
    vector* cCentres_ptr =  (vector*) this->mesh_.cellCentres().cdata();
    this->cCentres_ = MemPool::getInstance()->template push<vector>(cCentres_n, this->nCells_, cCentres_ptr);

    // Push cVolumes_ to memory pool:
    scalar* cVolumes_ptr = (scalar*) this->mesh_.cellVolumes().cdata();
    this->cVolumes_ = MemPool::getInstance()->template push<scalar>(cVolumes_n, this->nCells_, cVolumes_ptr);

    // Push fCentres_ to memory pool:
    vector* fCentres_ptr = (vector*) this->mesh_.faceCentres().cdata();
    this->fCentres_ = MemPool::getInstance()->template push<vector>(fCentres_n, this->nFaces_, fCentres_ptr);

    // Push fAreaVec_ to memory pool:
    vector* fAreaVec_ptr = (vector*) this->mesh_.faceAreas().cdata();
    this->fAreaVec_ = MemPool::getInstance()->template push<vector>(fAreaVec_n, this->nFaces_, fAreaVec_ptr);

    // Push fSrfArea_ to memory pool:
    scalar* fSrfArea_ptr = nullptr;
    this->fSrfArea_ = MemPool::getInstance()->template push<scalar>(fSrfArea_n, this->nFaces_, fSrfArea_ptr);
    // fSrfArea_ptr = (scalar*) this->mesh_.magSf().cdata();    // magSf() requires including "fvCFD.H"
                                                                // and magSf_ does not include boundary
                                                                // faces. Better compute it from fAreaVec_?

    // Push tempFlux_ to memory pool:
#ifdef __TEMPFLUXARRAY__
    scalar* tempFlux_ptr = nullptr;
    this->tempFlux_ = MemPool::getInstance()->template push<scalar>(tempFlux_n, this->nFaces_, tempFlux_ptr);
#endif

    // Push ccDist_ to memory pool:
    scalar* ccDist_ptr = nullptr;
    this->ccDist_ = MemPool::getInstance()->template push<scalar>(ccDist_n, this->nFaces_, ccDist_ptr);

    // Push ofDist_ to memory pool:
    scalar* ofDist_ptr = nullptr;
    this->ofDist_ = MemPool::getInstance()->template push<scalar>(ofDist_n, this->nFaces_, ofDist_ptr);

    // Push nfDist_ to memory pool:
    scalar* nfDist_ptr = nullptr;
    this->nfDist_ = MemPool::getInstance()->template push<scalar>(nfDist_n, this->nInternalFaces_, nfDist_ptr);

    // Push interp_ to memory pool:
    scalar* interp_ptr = nullptr;
    this->interp_ = MemPool::getInstance()->template push<scalar>(interp_n, this->nFaces_, interp_ptr);

    // Push owners_ to memory pool:
    label* owners_ptr = (label*) this->mesh_.owner().cdata();
    this->owners_ = MemPool::getInstance()->template push<label>(owners_n, this->nFaces_, owners_ptr);

    // Push neighs_ to memory pool:
    label* neighs_ptr = (label*) this->mesh_.neighbour().cdata();;
    this->neighs_ = MemPool::getInstance()->template push<label>(neighs_n, this->nInternalFaces_, neighs_ptr);

    // Additional lists for cell loop gradient computation
#ifdef __CELLLOOPGRADIENT__
    // Push ownerList_ to memory pool:
    label* ownerList_ptr = nullptr;
    this->ownerList_ = MemPool::getInstance()->template push<label>(ownerList_n, this->nInternalFaces_, ownerList_ptr);

    // Push ownerStart_ to memory pool:
    label* ownerStart_ptr = nullptr;
    this->ownerStart_ = MemPool::getInstance()->template push<label>(ownerStart_n, this->(nCells_+1), ownerStart_ptr);

    // Push neighList_ to memory pool:
    label* neighList_ptr = nullptr;
    this->neighList_ = MemPool::getInstance()->template push<label>(neighList_n, this-> nInternalFaces_, neighList_ptr);

    // Push neighStart_ to memory pool:
    label* neighStart_ptr = nullptr;
    this->neighStart_ = MemPool::getInstance()->template push<label>(neighStart_n, this->(nCells_+1), neighStart_ptr);
#endif

    // Compute distances used in the schemes
    computeDistances();

    // Compute lists for cell loops
#if defined(__CELLLOOPGRADIENT__)
    computeCellLoopLists();
#endif

    return;
};

// Destructor of the class (clear memory)
template <class MemPool>
Foam::deviceMesh<MemPool>::~deviceMesh()
{

    return;
}

// * * * * * * * * * * * * * Public Member Functions  * * * * * * * * * * * //

// This function is used to update the values of the distances.
template <class MemPool>
void Foam::deviceMesh<MemPool>::computeDistances()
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
template <class MemPool>
void Foam::deviceMesh<MemPool>::computeCellLoopLists()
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

template class Foam::deviceMesh<Foam::cpuMemoryPool>;
#ifdef have_cuda
template class Foam::deviceMesh<Foam::cudaMemoryPool>;
#endif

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

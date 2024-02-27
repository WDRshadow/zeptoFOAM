/*---------------------------------------------------------------------------*\
  =========                 |
  \\      /  F ield         | OpenFOAM: The Open Source CFD Toolbox
   \\    /   O peration     |
    \\  /    A nd           | www.openfoam.com
     \\/     M anipulation  |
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

\*---------------------------------------------------------------------------*/

#include "zero.H"

#include "deviceMesh.H"
#include "kernels.H"
#include "cudaField.H"
#include "global.cuh"
#include "deviceSurfaceField.H"
#include "deviceVolumeField.H"

// * * * * * * * * * * * * * * * * CUDA Kernels  * * * * * * * * * * * * * * //

__global__
void cudaMakeOwnerFaceDistInternal
(
    const int            nInternalFaces,
    const int    * const owners,
    const int    * const neighs,
    const double * const Cf,
    const double * const C,
          double * const ownerFaceDist
)
{
    // Computation
    int facei = blockIdx.x * blockDim.x + threadIdx.x;
    if (facei < nInternalFaces)
    {
        // Extract indices
        int own = owners[facei];
        int nei = neighs[facei];

        // Compute distance along x direction
        double xofDist = Cf[3*facei  + 0] - C[3*own + 0];

        // Compute distance along y direction
        double yofDist = Cf[3*facei  + 1] - C[3*own + 1];

        // Compute distance along z direction
        double zofDist = Cf[3*facei  + 2] - C[3*own + 2];

        // Store the distance
        ownerFaceDist[facei]  = sqrt(xofDist*xofDist + yofDist*yofDist + zofDist*zofDist);
    }

    return;
}

__global__
void cudaMakeOwnerFaceDistBoundary
(
    const int            beginFace,
    const int            endFace,
    const int    * const owners,
    const double * const Cf,
    const double * const C,
    const double * const Sf,
    const double * const magSf,
          double * const ownerFaceDist
)
{
    // Computation
    int facei = blockIdx.x * blockDim.x + threadIdx.x;
    int faceiAbs = facei + beginFace;
    if (facei <= endFace)
    {
        // Extract indices
        int own = owners[faceiAbs];

        // Compute distance component by component
        double xofDist = Cf[3*facei + 0] - C[3*own + 0];
        double yofDist = Cf[3*facei + 1] - C[3*own + 1];
        double zofDist = Cf[3*facei + 2] - C[3*own + 2];

        double magSfCoeff = 1.0 / magSf[facei];

        double nx = Sf[3*facei  + 0]*magSfCoeff;
        double ny = Sf[3*facei  + 1]*magSfCoeff;
        double nz = Sf[3*facei  + 2]*magSfCoeff;

        // Store the distances
        ownerFaceDist[faceiAbs]  = xofDist*nx + yofDist*ny + zofDist*nz;
    }

    return;
}

__global__
void cudaMakeNeighFaceDistInternal
(
    const int            nInternalFaces,
    const int    * const owners,
    const int    * const neighs,
    const double * const Cf,
    const double * const C,
          double * const neighFaceDist
)
{
    // Computation
    int facei = blockIdx.x * blockDim.x + threadIdx.x;
    if (facei < nInternalFaces)
    {
        // Extract indices
        int own = owners[facei];
        int nei = neighs[facei];

        // Compute distance along x direction
        double xnfDist = Cf[3*facei  + 0] - C[3*nei + 0];

        // Compute distance along y direction
        double ynfDist = Cf[3*facei  + 1] - C[3*nei + 1];

        // Compute distance along z direction
        double znfDist = Cf[3*facei  + 2] - C[3*nei + 2];

        // Store the distance
        neighFaceDist[facei]  = sqrt(xnfDist*xnfDist + ynfDist*ynfDist + znfDist*znfDist);
    }

    return;
}

__global__
void cudaMakeCellCentreDistInternal
(
    const int            nInternalFaces,
    const int    * const owners,
    const int    * const neighs,
    const double * const C,
          double * const cellCentreDist
)
{
    // Computation
    int facei = blockIdx.x * blockDim.x + threadIdx.x;
    if (facei < nInternalFaces)
    {
        // Extract indices
        int own = owners[facei];
        int nei = neighs[facei];

        // Compute distance along x direction
        double xccDist = C[3*own + 0] - C[3*nei + 0];

        // Compute distance along y direction
        double yccDist = C[3*own + 1] - C[3*nei + 1];

        // Compute distance along z direction
        double zccDist = C[3*own + 2] - C[3*nei + 2];

        // Store the distance
        cellCentreDist[facei] = sqrt(xccDist*xccDist + yccDist*yccDist + zccDist*zccDist);
    }

    return;
}

/* __global__
void cudaMakeSfInternal
(
    const int            nInternalFaces,
    const double * const Sf,
          double * const magSf
)
{
    // Computation
    int facei = blockIdx.x * blockDim.x + threadIdx.x;
    if (facei < nInternalFaces)
    {
        magSf[facei] = sqrt(Sf[3*facei + 0]*Sf[3*facei + 0] +
                            Sf[3*facei + 1]*Sf[3*facei + 1] +
                            Sf[3*facei + 2]*Sf[3*facei + 2]);
    }

    return;
}

__global__
void cudaMakeSfBoundary
(
    const int            beginFace,
    const int            endFace,
    const double * const Sf,
          double * const magSf
)
{
    int facei = beginFace + blockIdx.x * blockDim.x + threadIdx.x;
    if (facei < endFace)
    {
        magSf[facei] = sqrt(Sf[3*facei + 0]*Sf[3*facei + 0] +
                            Sf[3*facei + 1]*Sf[3*facei + 1] +
                            Sf[3*facei + 2]*Sf[3*facei + 2]);;
    }

    return;
} */

// * * * * * * * * * * * *  Public Member Functions * * * * * * * * * * * *  //

//- Compute distance between face centre and owner cell centre
template <template <class> class deviceField>
void Foam::deviceMesh<deviceField>::makeOwnerFaceDist() const
{
    this->ownerFaceDist_ = new deviceSurfaceField<deviceField, scalar>("ownerFaceDist", *this);
    int numBlocks = (nInternalFaces_ + NUM_THREADS_PER_BLOCK - 1) / NUM_THREADS_PER_BLOCK;
    cudaMakeOwnerFaceDistInternal<<<numBlocks, NUM_THREADS_PER_BLOCK>>>
    (
        nInternalFaces_,
        owner_.cdata(),
        neighbour_.cdata(),
        reinterpret_cast<const double*>(Cf().internalField().cdata()),
        reinterpret_cast<const double*>(C().internalField().cdata()),
        this->ownerFaceDist_->internalField().data()
    );
    CHECK_LAST_CUDA_ERROR();
    for (int patchId = 0; patchId < boundaryMesh_.size(); patchId++)
    {
        const int beginFace = boundaryMesh_[patchId].begin();
        const int endFace = boundaryMesh_[patchId].end();
        int numBlocks       = (endFace - beginFace + NUM_THREADS_PER_BLOCK) / NUM_THREADS_PER_BLOCK;
        cudaMakeOwnerFaceDistBoundary<<<numBlocks, NUM_THREADS_PER_BLOCK>>>
        (
            beginFace,
            endFace,
            owner_.cdata(),
            reinterpret_cast<const double*>(Cf().boundaryField()[patchId].cdata()),
            reinterpret_cast<const double*>(C().internalField().cdata()),
            reinterpret_cast<const double*>(Sf().boundaryField()[patchId].cdata()),
            magSf().boundaryField()[patchId].cdata(),
            this->ownerFaceDist_->boundaryField()[patchId].data()
        );
        CHECK_LAST_CUDA_ERROR();
        deviceSynchronize();
    }
    return;
};

//- Compute distance between face centre and neighbour cell centre
template <template <class> class deviceField>
void Foam::deviceMesh<deviceField>::makeNeighFaceDist() const
{
    this->neighFaceDist_ = new deviceField<scalar>(this->mesh_.nInternalFaces(), Zero);
    int numBlocks = (nInternalFaces_ + NUM_THREADS_PER_BLOCK - 1) / NUM_THREADS_PER_BLOCK;
    cudaMakeNeighFaceDistInternal<<<numBlocks, NUM_THREADS_PER_BLOCK>>>
    (
        nInternalFaces_,
        owner_.cdata(),
        neighbour_.cdata(),
        reinterpret_cast<const double*>(Cf().internalField().cdata()),
        reinterpret_cast<const double*>(C().internalField().cdata()),
        neighFaceDist_->data()
    );
    CHECK_LAST_CUDA_ERROR();
    return;
};

//- Compute distance between the centres of neighbouring cells
template <template <class> class deviceField>
void Foam::deviceMesh<deviceField>::makeCellCentreDist() const
{
    this->cellCentreDist_ = new deviceField<scalar>(this->mesh_.nInternalFaces(), Zero);
    int numBlocks = (nInternalFaces_ + NUM_THREADS_PER_BLOCK - 1) / NUM_THREADS_PER_BLOCK;
    cudaMakeCellCentreDistInternal<<<numBlocks, NUM_THREADS_PER_BLOCK>>>
    (
        nInternalFaces_,
        owner_.cdata(),
        neighbour_.cdata(),
        reinterpret_cast<const double*>(C().internalField().cdata()),
        cellCentreDist_->data()
    );
    CHECK_LAST_CUDA_ERROR();
    return;
};

// This function computes lists for cell loops.
template <template <class> class deviceField>
void Foam::deviceMesh<deviceField>::computeCellLoopLists() const
{
#ifdef __CELLLOOPGRADIENT__
    /* kernels::ComputeCellLoopLists
    (
        nCells_,
        nInternalFaces_,
        owner_,
        neighbour_,
        ownerList_,
        neighList_
    );
    kernels::LDUSYSComputeCellLoopStarts
    (
        nCells_,
        nInternalFaces_,
        owner_,
        neighbour_,
        ownerList_,
        neighList_,
        ownerStart_,
        neighStart_
    ); */
#endif
    return;
};

// * * * * * * * * * * * *  Explicit instantiations * * * * * * * * * * * *  //

template void Foam::deviceMesh<Foam::cudaField>::makeOwnerFaceDist() const;
template void Foam::deviceMesh<Foam::cudaField>::makeNeighFaceDist() const;
template void Foam::deviceMesh<Foam::cudaField>::makeCellCentreDist() const;

template void Foam::deviceMesh<Foam::cudaField>::computeCellLoopLists() const;

// ************************************************************************* //

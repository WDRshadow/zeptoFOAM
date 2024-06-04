/*---------------------------------------------------------------------------*\
-------------------------------------------------------------------------------
    Copyright (C) 2023-2024 CINECA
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

\*---------------------------------------------------------------------------*/

#include "cudaMeshExecutor.H"
#include "deviceMesh.H"
#include "deviceGeometricField.H"
#include "cudaError.H"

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
    const int idx = blockIdx.x * blockDim.x + threadIdx.x;
    const int stride = gridDim.x * blockDim.x;
    for(int facei = idx; facei < nInternalFaces; facei += stride)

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
    const int            patchSize,
    const int    * const owners,
    const double * const Cf,
    const double * const C,
    const double * const Sf,
    const double * const magSf,
          double * const ownerFaceDist
)
{
    // Computation
    const int idx = blockIdx.x * blockDim.x + threadIdx.x;
    const int stride = gridDim.x * blockDim.x;
    for (int facei = idx; facei < patchSize; facei += stride)
    {
        // Extract indices
        int own = owners[facei + beginFace];

        // Compute distance component by component
        double xofDist = Cf[3*facei + 0] - C[3*own + 0];
        double yofDist = Cf[3*facei + 1] - C[3*own + 1];
        double zofDist = Cf[3*facei + 2] - C[3*own + 2];

        double magSfCoeff = 1.0 / magSf[facei];

        double nx = Sf[3*facei  + 0]*magSfCoeff;
        double ny = Sf[3*facei  + 1]*magSfCoeff;
        double nz = Sf[3*facei  + 2]*magSfCoeff;

        // Store the distances
        ownerFaceDist[facei + beginFace]  = xofDist*nx + yofDist*ny + zofDist*nz;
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
    const int idx = blockIdx.x * blockDim.x + threadIdx.x;
    const int stride = gridDim.x * blockDim.x;
    for (int facei = idx; facei < nInternalFaces; facei += stride)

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
    const int idx = blockIdx.x * blockDim.x + threadIdx.x;
    const int stride = gridDim.x * blockDim.x;
    for(int facei = idx; facei < nInternalFaces; facei += stride)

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
    const int idx = blockIdx.x * blockDim.x + threadIdx.x;
    const int stride = gridDim.x * blockDim.x;
    for(int facei = idx; facei < nInternalFaces; facei += stride)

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

// * * * * * * * * * * * * Public Member Functions * * * * * * * * * * * * * //

void Foam::cudaMeshExecutor::makeOwnerFaceDistInternal
(
    const deviceMesh& mesh,
    deviceField<scalar>& iownerFaceDist
) const
{
    int numBlocks = (mesh.nInternalFaces() + NUM_THREADS_PER_BLOCK - 1) / NUM_THREADS_PER_BLOCK;
    cudaMakeOwnerFaceDistInternal<<<numBlocks, NUM_THREADS_PER_BLOCK>>>
    (
        mesh.nInternalFaces(),
        mesh.owner().cdata(),
        mesh.neighbour().cdata(),
        reinterpret_cast<const double*>(mesh.Cf().internalField().cdata()),
        reinterpret_cast<const double*>(mesh.C().internalField().cdata()),
        iownerFaceDist .data()
    );
    CHECK_LAST_CUDA_ERROR();
    return;
}

void Foam::cudaMeshExecutor::makeOwnerFaceDistBoundary
(
    const deviceMesh& mesh,
    devicePatchField<scalar>& pownerFaceDist
) const
{
    const label patchi = pownerFaceDist.patch().index();
    const label patchSize = mesh.boundaryMesh()[patchi].size();
    int numBlocks = (patchSize + NUM_THREADS_PER_BLOCK - 1) / NUM_THREADS_PER_BLOCK;
    cudaMakeOwnerFaceDistBoundary<<<numBlocks, NUM_THREADS_PER_BLOCK>>>
    (
        mesh.boundaryMesh()[patchi].begin(),
        patchSize,
        mesh.owner().cdata(),
        reinterpret_cast<const double*>(mesh.Cf().boundaryField()[patchi].cdata()),
        reinterpret_cast<const double*>(mesh.C().internalField().cdata()),
        reinterpret_cast<const double*>(mesh.Sf().boundaryField()[patchi].cdata()),
        mesh.magSf().boundaryField()[patchi].cdata(),
        pownerFaceDist.data()
    );
    CHECK_LAST_CUDA_ERROR();
    return;
}

//- Compute distance between face centre and neighbour cell centre
void Foam::cudaMeshExecutor::makeNeighFaceDist
(
    const deviceMesh& mesh,
    deviceField<scalar>& neighFaceDist
) const
{
    int numBlocks = (mesh.nInternalFaces() + NUM_THREADS_PER_BLOCK - 1) / NUM_THREADS_PER_BLOCK;
    cudaMakeNeighFaceDistInternal<<<numBlocks, NUM_THREADS_PER_BLOCK>>>
    (
        mesh.nInternalFaces(),
        mesh.owner().cdata(),
        mesh.neighbour().cdata(),
        reinterpret_cast<const double*>(mesh.Cf().internalField().cdata()),
        reinterpret_cast<const double*>(mesh.C().internalField().cdata()),
        neighFaceDist.data()
    );
    CHECK_LAST_CUDA_ERROR();
    return;
}

//- Compute distance between the centres of neighbouring cells
void Foam::cudaMeshExecutor::makeCellCentreDist
(
    const deviceMesh& mesh,
    deviceField<scalar>& cellCentreDist
) const
{
    int numBlocks = (mesh.nInternalFaces() + NUM_THREADS_PER_BLOCK - 1) / NUM_THREADS_PER_BLOCK;
    cudaMakeCellCentreDistInternal<<<numBlocks, NUM_THREADS_PER_BLOCK>>>
    (
        mesh.nInternalFaces(),
        mesh.owner().cdata(),
        mesh.neighbour().cdata(),
        reinterpret_cast<const double*>(mesh.C().internalField().cdata()),
        cellCentreDist.data()
    );
    CHECK_LAST_CUDA_ERROR();
    return;
}

// * * * * * * * * * * * * * Explicit instantiations  * * * * * * * * * * * //

// ************************************************************************* //


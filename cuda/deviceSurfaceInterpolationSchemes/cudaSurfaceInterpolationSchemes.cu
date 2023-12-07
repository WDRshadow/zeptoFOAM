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


#ifdef have_cuda
// ************************************************************************* //

#include "cudaSurfaceInterpolationSchemes.cuh"

// * * * * * * * * * * * * * * * * CUDA Kernels  * * * * * * * * * * * * * * //

template <int nComps>
__global__
void interpolateVolumeToSurface_internalCells_kernel
(
    const int            nComp,
    const int            nInternalFaces,
    const int *    const owners,
    const int *    const neighs,
    const double * const cellValuesSource,
    const double * const weights,
          double * const faceValuesTarget
)
{
    int iFace = blockIdx.x * blockDim.x + threadIdx.x;
    if (iFace < nInternalFaces)
    {
        // Extract indices
        int iOwner = owners[iFace];
        int iNeigh = neighs[iFace];

        // Get the interpolation coefficient
        double f1 = weights[iFace];
        double f2 = 1.0 - f1;

        for (int iComp=0; iComp<nComps; ++iComp)
        {
            faceValuesTarget[iComp + iFace*nComps] =
                (f1 * cellValuesSource[iComp + iOwner*nComps] +
                 f2 * cellValuesSource[iComp + iNeigh*nComps]);
	    }
    }
    return;
}

template <int nComps>
__global__
void interpolateVolumeToSurface_boundaryCells_kernel
(
    const int            nComp,
    const int            beginFace,
    const int            endFace,
    const int *    const owners,
    const double * const cellValuesSource,
          double * const faceValuesTarget
)
{
    int iLocFace = blockIdx.x * blockDim.x + threadIdx.x;
    int iFace = beginFace + iLocFace;
    if (iFace < endFace)
    {
        // Extract indices
        int iOwner = owners[iFace];

        for (int iComp=0; iComp<nComps; ++iComp)
        {
            faceValuesTarget[iComp + iLocFace*nComps] =
                cellValuesSource[iComp + iOwner*nComps];
	    /*printf("iLocFace %d, iFace %d, iOwner %d, iComp %d, faceValues %f, cellValues %f\n",
		    iLocFace, iFace, iOwner, iComp, faceValuesTarget[iLocFace * nComp + iComp],
		    cellValuesSource[iOwner * nComp + iComp]); */
        }
    }
    return;
}

__global__
void computeWeights_internalCells_kernel
(
    const int            nInternalFaces,
    const int    * const owner,
    const int    * const neighbour,
    const double * const C,
    const double * const Cf,
    const double * const Sf,
          double * const w
)
{
    int iFace = blockIdx.x * blockDim.x + threadIdx.x;
    if (iFace < nInternalFaces)
    {
        // Extract indices
        int iOwner = owner[iFace];
        int iNeigh = neighbour[iFace];

        double SfdOwn  = Sf[3*iFace+0] * (Cf[3*iFace+0] - C[3*iOwner+0]);
               SfdOwn += Sf[3*iFace+1] * (Cf[3*iFace+1] - C[3*iOwner+1]);
               SfdOwn += Sf[3*iFace+2] * (Cf[3*iFace+2] - C[3*iOwner+2]);
        double SfdNei  = Sf[3*iFace+0] * (C[3*iNeigh+0] - Cf[3*iFace+0]);
               SfdNei += Sf[3*iFace+1] * (C[3*iNeigh+1] - Cf[3*iFace+1]);
               SfdNei += Sf[3*iFace+2] * (C[3*iNeigh+2] - Cf[3*iFace+2]);
        SfdOwn = std::abs(SfdOwn);
        SfdNei = std::abs(SfdNei);
        if (std::abs(SfdOwn + SfdNei) > 1.0e-12)
        {
            w[iFace] = SfdNei/(SfdOwn + SfdNei);
        }
        else
        {
            w[iFace] = 0.5;
        }
    }
    return;
}

__global__
void computeDeltaCoeffs_internalCells_kernel
(
    const int            nInternalFaces,
    const double * const ccDists,
          double * const deltaCoeffs
)
{
    // Computation
    int iFace = blockIdx.x * blockDim.x + threadIdx.x;
    if (iFace < nInternalFaces)
    {
        deltaCoeffs[iFace] = 1.0 / ccDists[iFace];
    }
    return;
}

__global__
void computeDeltaCoeffs_boundaryCells_kernel
(
    const int            beginFace,
    const int            endFace,
    const double * const cfDists,
          double * const deltaCoeffs
)
{
    // Computation
    int iLocFace = blockIdx.x * blockDim.x + threadIdx.x;
    int iFace = beginFace + iLocFace;
    if (iFace < endFace)
    {
        deltaCoeffs[iLocFace] = 1.0 / cfDists[iFace];
    }
    return;
}

// * * * * * * * * * * * * * *  Wrapper functions * * * * * * * * * * * * * * //

template <int nComps>
void cudaKernels::interpolateVolumeToSurface_internalCells
(
    const int            nComp,
    const int            nInternalFaces,
    const int *    const owners,
    const int *    const neighs,
    const double * const cellValuesSource,
    const double * const weights,
          double * const faceValuesTarget
)
{
    int numBlocks       = nInternalFaces / NUM_THREADS_PER_BLOCK + 1;
    interpolateVolumeToSurface_internalCells_kernel<nComps><<<numBlocks, NUM_THREADS_PER_BLOCK>>>
    (
        nComp,
        nInternalFaces,
        owners,
        neighs,
        cellValuesSource,
        weights,
        faceValuesTarget
    );
    CHECK_LAST_CUDA_ERROR();
    return;
}

template <int nComps>
void cudaKernels::interpolateVolumeToSurface_boundaryCells
(
    const int            nComp,
    const int            beginFace,
    const int            endFace,
    const int *    const owners,
    const double * const cellValuesSource,
          double * const faceValuesTarget
)
{
    int numBlocks       = (endFace - beginFace + 1) / NUM_THREADS_PER_BLOCK + 1;
    interpolateVolumeToSurface_boundaryCells_kernel<nComps><<<numBlocks, NUM_THREADS_PER_BLOCK>>>
    (
        nComp,
        beginFace,
        endFace,
        owners,
        cellValuesSource,
        faceValuesTarget
    );
    CHECK_LAST_CUDA_ERROR();
    return;
}

void cudaKernels::computeWeights_internalCells
(
    const int            nInternalFaces,
    const int    * const owner,
    const int    * const neighbour,
    const double * const C,
    const double * const Cf,
    const double * const Sf,
          double * const w
)
{
    int numBlocks       = nInternalFaces / NUM_THREADS_PER_BLOCK + 1;
    computeWeights_internalCells_kernel<<<numBlocks, NUM_THREADS_PER_BLOCK>>>
    (
        nInternalFaces,
        owner,
        neighbour,
        C,
        Cf,
        Sf,
        w
    );
    CHECK_LAST_CUDA_ERROR();
    return;
}

void cudaKernels::computeDeltaCoeffs_internalCells
(
    const int            nInternalFaces,
    const double * const ccDists,
          double * const deltaCoeffs
)
{
    int numBlocks       = nInternalFaces / NUM_THREADS_PER_BLOCK + 1;
    computeDeltaCoeffs_internalCells_kernel<<<numBlocks, NUM_THREADS_PER_BLOCK>>>
    (
        nInternalFaces,
        ccDists,
        deltaCoeffs
    );
    CHECK_LAST_CUDA_ERROR();
    return;
}

void cudaKernels::computeDeltaCoeffs_boundaryCells
(
    const int            beginFace,
    const int            endFace,
    const double * const cfDists,
          double * const deltaCoeffs
)
{
    int numBlocks       = (endFace - beginFace + 1) / NUM_THREADS_PER_BLOCK + 1;
    computeDeltaCoeffs_boundaryCells_kernel<<<numBlocks, NUM_THREADS_PER_BLOCK>>>
    (
        beginFace,
        endFace,
        cfDists,
        deltaCoeffs
    );
    CHECK_LAST_CUDA_ERROR();
    return;
}

void cudaKernels::computeNonOrthoDeltaCoeffs_internalCells
(
    const int            nInternalFaces,
    const int *          owners,
    const int *          neighs,
    const double * const C,
    const double * const Sf,
    const double * const magSf,
          double * const nonOrthoDeltaCoeffs
)
{
/*     // Computation
    for (int iFace = 0; iFace<nInternalFaces; ++iFace)
    {
        // Extract indices
        int iOwner = owners[iFace];
        int iNeighs = neighs[iFace];

        double delta;
        double magDelta = 0;
        double unitSf;
        double unitSfDelta = 0;

        for(int i=0; i<3; ++i)
        {
            delta = C[iNeighs*3+i] - C[iOwner*3+i];
            magDelta += delta * delta;
            unitSf = Sf[iFace*3+i]/magSf[iFace];
            unitSfDelta += delta * unitSf;
        }

        magDelta = sqrt(magDelta);
        nonOrthoDeltaCoeffs[iFace] = 1.0 / fmax(unitSfDelta, 0.05*magDelta);
    } */
    return;
}

void cudaKernels::computeNonOrthoDeltaCoeffs_boundaryCells
(
    const int            beginFace,
    const int            endFace,
    const int *          owners,
    const double * const C,
    const double * const Cf,
    const double * const Sf,
    const double * const magSf,
          double * const nonOrthoDeltaCoeffs
)
{
/*     // Computation
    for (int iFace = beginFace; iFace < endFace; ++iFace)
    {
        int iLocFace = iFace - beginFace;
        // Extract indices
        int iOwner = owners[iFace];

        double delta;
        double magDelta = 0;
        double unitSf;
        double unitSfDelta = 0;

        for(int i=0; i<3; ++i)
        {
            delta = Cf[iFace*3+i] - C[iOwner*3+i];
            magDelta += delta * delta;
            unitSf = Sf[iFace*3+i]/magSf[iFace];
            unitSfDelta += delta * unitSf;
        }

        magDelta = sqrt(magDelta);
        nonOrthoDeltaCoeffs[iLocFace] = 1.0 / fmax(unitSfDelta, 0.05*magDelta);
    } */
    return;
}

// ************************************************************************* //
// Explicit instantation

template void cudaKernels::interpolateVolumeToSurface_internalCells<1>
(
    const int            nComp,
    const int            nInternalFaces,
    const int *    const owners,
    const int *    const neighs,
    const double * const cellValuesSource,
    const double * const weights,
          double * const faceValuesTarget
);

template void cudaKernels::interpolateVolumeToSurface_internalCells<3>
(
    const int            nComp,
    const int            nInternalFaces,
    const int *    const owners,
    const int *    const neighs,
    const double * const cellValuesSource,
    const double * const weights,
          double * const faceValuesTarget
);

template void cudaKernels::interpolateVolumeToSurface_boundaryCells<1>
(
    const int            nComp,
    const int            beginFace,
    const int            endFace,
    const int *    const owners,
    const double * const cellValuesSource,
          double * const faceValuesTarget
);

template void cudaKernels::interpolateVolumeToSurface_boundaryCells<3>
(
    const int            nComp,
    const int            beginFace,
    const int            endFace,
    const int *    const owners,
    const double * const cellValuesSource,
          double * const faceValuesTarget
);

template __global__ void interpolateVolumeToSurface_internalCells_kernel<1>
(
    const int            nComp,
    const int            nInternalFaces,
    const int *    const owners,
    const int *    const neighs,
    const double * const cellValuesSource,
    const double * const weights,
          double * const faceValuesTarget
);

template __global__ void interpolateVolumeToSurface_internalCells_kernel<3>
(
    const int            nComp,
    const int            nInternalFaces,
    const int *    const owners,
    const int *    const neighs,
    const double * const cellValuesSource,
    const double * const weights,
          double * const faceValuesTarget
);

template __global__ void interpolateVolumeToSurface_boundaryCells_kernel<1>
(
    const int            nComp,
    const int            beginFace,
    const int            endFace,
    const int *    const owners,
    const double * const cellValuesSource,
          double * const faceValuesTarget
);

template __global__ void interpolateVolumeToSurface_boundaryCells_kernel<3>
(
    const int            nComp,
    const int            beginFace,
    const int            endFace,
    const int *    const owners,
    const double * const cellValuesSource,
          double * const faceValuesTarget
);

// ************************************************************************* //
#endif

// ************************************************************************* //

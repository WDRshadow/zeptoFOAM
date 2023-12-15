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
void cudaInterpolateVolumeToSurfaceInternal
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
    int facei = blockIdx.x * blockDim.x + threadIdx.x;
    if (facei < nInternalFaces)
    {
        // Extract indices
        int own = owners[facei];
        int nei = neighs[facei];

        // Get the interpolation coefficient
        double f1 = weights[facei];
        double f2 = 1.0 - f1;

        for (int cmpt=0; cmpt < nComps; ++cmpt)
        {
            faceValuesTarget[cmpt + facei*nComps] =
                (f1*cellValuesSource[cmpt + own*nComps] +
                 f2*cellValuesSource[cmpt + nei*nComps]);
        }
    }
    return;
}

template <int nComps>
__global__
void cudaInterpolateVolumeToSurfaceBoundary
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
    int facei = beginFace + iLocFace;
    if (facei < endFace)
    {
        // Extract indices
        int own = owners[facei];

        for (int cmpt=0; cmpt < nComps; ++cmpt)
        {
            faceValuesTarget[cmpt + iLocFace*nComps] =
                cellValuesSource[cmpt + own*nComps];
        }
    }
    return;
}

__global__
void cudaComputeWeightsInternal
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
    int facei = blockIdx.x * blockDim.x + threadIdx.x;
    if (facei < nInternalFaces)
    {
        // Extract indices
        int own = owner[facei];
        int nei = neighbour[facei];

        double SfdOwn  = Sf[3*facei + 0] * (Cf[3*facei + 0] - C[3*own + 0]);
               SfdOwn += Sf[3*facei + 1] * (Cf[3*facei + 1] - C[3*own + 1]);
               SfdOwn += Sf[3*facei + 2] * (Cf[3*facei + 2] - C[3*own + 2]);
        double SfdNei  = Sf[3*facei + 0] * (C[3*nei + 0] - Cf[3*facei + 0]);
               SfdNei += Sf[3*facei + 1] * (C[3*nei + 1] - Cf[3*facei + 1]);
               SfdNei += Sf[3*facei + 2] * (C[3*nei + 2] - Cf[3*facei + 2]);
        SfdOwn = std::abs(SfdOwn);
        SfdNei = std::abs(SfdNei);
        if (std::abs(SfdOwn + SfdNei) > 1.0e-12)
        {
            w[facei] = SfdNei/(SfdOwn + SfdNei);
        }
        else
        {
            w[facei] = 0.5;
        }
    }
    return;
}

__global__
void cudaComputeDeltaCoeffsInternal
(
    const int            nInternalFaces,
    const double * const ccDists,
          double * const deltaCoeffs
)
{
    // Computation
    int facei = blockIdx.x * blockDim.x + threadIdx.x;
    if (facei < nInternalFaces)
    {
        deltaCoeffs[facei] = 1.0/ccDists[facei];
    }
    return;
}

__global__
void cudaComputeDeltaCoeffsBoundary
(
    const int            beginFace,
    const int            endFace,
    const double * const cfDists,
          double * const deltaCoeffs
)
{
    // Computation
    int iLocFace = blockIdx.x * blockDim.x + threadIdx.x;
    int facei = beginFace + iLocFace;
    if (facei < endFace)
    {
        deltaCoeffs[iLocFace] = 1.0/cfDists[facei];
    }
    return;
}

// * * * * * * * * * * * * * *  Wrapper functions * * * * * * * * * * * * * * //

template <int nComps>
void cudaKernels::interpolateVolumeToSurfaceInternal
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
    cudaInterpolateVolumeToSurfaceInternal<nComps><<<numBlocks, NUM_THREADS_PER_BLOCK>>>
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
void cudaKernels::interpolateVolumeToSurfaceBoundary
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
    cudaInterpolateVolumeToSurfaceBoundary<nComps><<<numBlocks, NUM_THREADS_PER_BLOCK>>>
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

void cudaKernels::computeWeightsInternal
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
    cudaComputeWeightsInternal<<<numBlocks, NUM_THREADS_PER_BLOCK>>>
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

void cudaKernels::computeDeltaCoeffsInternal
(
    const int            nInternalFaces,
    const double * const ccDists,
          double * const deltaCoeffs
)
{
    int numBlocks       = nInternalFaces / NUM_THREADS_PER_BLOCK + 1;
    cudaComputeDeltaCoeffsInternal<<<numBlocks, NUM_THREADS_PER_BLOCK>>>
    (
        nInternalFaces,
        ccDists,
        deltaCoeffs
    );
    CHECK_LAST_CUDA_ERROR();
    return;
}

void cudaKernels::computeDeltaCoeffsBoundary
(
    const int            beginFace,
    const int            endFace,
    const double * const cfDists,
          double * const deltaCoeffs
)
{
    int numBlocks       = (endFace - beginFace + 1) / NUM_THREADS_PER_BLOCK + 1;
    cudaComputeDeltaCoeffsBoundary<<<numBlocks, NUM_THREADS_PER_BLOCK>>>
    (
        beginFace,
        endFace,
        cfDists,
        deltaCoeffs
    );
    CHECK_LAST_CUDA_ERROR();
    return;
}

void cudaKernels::computeNonOrthoDeltaCoeffsInternal
(
    const int            nInternalFaces,
    const int * const owners,
    const int * const neighs,
    const double * const C,
    const double * const Sf,
    const double * const magSf,
          double * const nonOrthoDeltaCoeffs
)
{
/*     // Computation
    for (int facei = 0; facei < nInternalFaces; ++facei)
    {
        // Extract indices
        int own = owners[facei];
        int neis = neighs[facei];

        double delta;
        double magDelta = 0;
        double unitSf;
        double unitSfDelta = 0;

        for(int i=0; i<3; ++i)
        {
            delta = C[neis*3+i] - C[own*3+i];
            magDelta += delta * delta;
            unitSf = Sf[facei*3+i]/magSf[facei];
            unitSfDelta += delta * unitSf;
        }

        magDelta = sqrt(magDelta);
        nonOrthoDeltaCoeffs[facei] = 1.0 / fmax(unitSfDelta, 0.05*magDelta);
    } */
    return;
}

void cudaKernels::computeNonOrthoDeltaCoeffsBoundary
(
    const int            beginFace,
    const int            endFace,
    const int * const owners,
    const double * const C,
    const double * const Cf,
    const double * const Sf,
    const double * const magSf,
          double * const nonOrthoDeltaCoeffs
)
{
/*     // Computation
    for (int facei = beginFace; facei < endFace; ++facei)
    {
        int iLocFace = facei - beginFace;
        // Extract indices
        int own = owners[facei];

        double delta;
        double magDelta = 0;
        double unitSf;
        double unitSfDelta = 0;

        for(int i=0; i<3; ++i)
        {
            delta = Cf[facei*3+i] - C[own*3+i];
            magDelta += delta * delta;
            unitSf = Sf[facei*3+i]/magSf[facei];
            unitSfDelta += delta * unitSf;
        }

        magDelta = sqrt(magDelta);
        nonOrthoDeltaCoeffs[iLocFace] = 1.0 / fmax(unitSfDelta, 0.05*magDelta);
    } */
    return;
}

// ************************************************************************* //
// Explicit instantation

template void cudaKernels::interpolateVolumeToSurfaceInternal<1>
(
    const int            nComp,
    const int            nInternalFaces,
    const int *    const owners,
    const int *    const neighs,
    const double * const cellValuesSource,
    const double * const weights,
          double * const faceValuesTarget
);

template void cudaKernels::interpolateVolumeToSurfaceInternal<3>
(
    const int            nComp,
    const int            nInternalFaces,
    const int *    const owners,
    const int *    const neighs,
    const double * const cellValuesSource,
    const double * const weights,
          double * const faceValuesTarget
);

template void cudaKernels::interpolateVolumeToSurfaceBoundary<1>
(
    const int            nComp,
    const int            beginFace,
    const int            endFace,
    const int *    const owners,
    const double * const cellValuesSource,
          double * const faceValuesTarget
);

template void cudaKernels::interpolateVolumeToSurfaceBoundary<3>
(
    const int            nComp,
    const int            beginFace,
    const int            endFace,
    const int *    const owners,
    const double * const cellValuesSource,
          double * const faceValuesTarget
);

template __global__ void cudaInterpolateVolumeToSurfaceInternal<1>
(
    const int            nComp,
    const int            nInternalFaces,
    const int *    const owners,
    const int *    const neighs,
    const double * const cellValuesSource,
    const double * const weights,
          double * const faceValuesTarget
);

template __global__ void cudaInterpolateVolumeToSurfaceInternal<3>
(
    const int            nComp,
    const int            nInternalFaces,
    const int *    const owners,
    const int *    const neighs,
    const double * const cellValuesSource,
    const double * const weights,
          double * const faceValuesTarget
);

template __global__ void cudaInterpolateVolumeToSurfaceBoundary<1>
(
    const int            nComp,
    const int            beginFace,
    const int            endFace,
    const int *    const owners,
    const double * const cellValuesSource,
          double * const faceValuesTarget
);

template __global__ void cudaInterpolateVolumeToSurfaceBoundary<3>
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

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
void cudaInterpolateInternal
(
    const int            nInternalFaces,
    const int *    const owner,
    const int *    const neighbour,
    const double * const vf,
    const double * const weights,
          double * const sf
)
{
    int facei = blockIdx.x * blockDim.x + threadIdx.x;
    if (facei < nInternalFaces)
    {
        // Extract indices
        int own = owner[facei];
        int nei = neighbour[facei];

        // Get the interpolation coefficient
        double weight = weights[facei];

        for (int cmpt = 0; cmpt<nComps; ++cmpt)
        {
            sf[cmpt + facei*nComps] = weight * (vf[cmpt + own*nComps] - vf[cmpt + nei*nComps])
                                    + vf[cmpt + nei*nComps];
        }
    }
    return;
}

template <int nComps>
__global__
void cudaInterpolateBoundary
(
    const int            beginFace,
    const int            endFace,
    const double * const vf,
          double * const sf
)
{
    int nBoundaryFaces = endFace - beginFace;
    int facei = blockIdx.x * blockDim.x + threadIdx.x;
    if (facei < nBoundaryFaces)
    {
        for (int cmpt = 0; cmpt < nComps; ++cmpt)
        {
            sf[cmpt + facei*nComps] = vf[cmpt + facei*nComps];
        }
    }
    return;
}

template <int nComps>
__global__
void cudaCopyInternalToBoundary
(
    const int            beginFace,
    const int            endFace,
    const int    * const owner,
    const double * const vf,
          double * const sf
)
{
    // Computation
    int nBoundaryFaces = endFace - beginFace;
    int facei = blockIdx.x * blockDim.x + threadIdx.x;
    if (facei < nBoundaryFaces)
    {
        int globFacei = facei + beginFace;
        for (int cmpt = 0; cmpt < nComps; ++cmpt)
        {
            sf[cmpt + facei*nComps] = vf[cmpt + owner[globFacei]*nComps];
        }
    }
}

template <int nComps>
__global__
void cudaDotInterpolateInternal
(
    const int            nInternalFaces,
    const int *    const owner,
    const int *    const neighbour,
    const double * const Sf,
    const double * const vf,
    const double * const weights,
          double * const sf
)
{
    int facei = blockIdx.x * blockDim.x + threadIdx.x;
    if (facei < nInternalFaces)
    {
        for (int fqa0; facei < nInternalFaces; ++facei)
        {
            // Extract indices
            int own = owner[facei];
            int nei = neighbour[facei];

            sf[facei] = 0.;
            for (int cmpt = 0; cmpt < nComps; ++cmpt)
            {
                sf[facei] += Sf[cmpt + facei*3] * (weights[facei]*(vf[cmpt + own*nComps] - vf[cmpt + nei*nComps])
                            + vf[cmpt + nei*nComps]);
            }
        }
    }
}

template <int nComps>
__global__
void cudaDotInterpolateBoundary
(
    const int            beginFace,
    const int            endFace,
    const double * const Sf,
    const double * const vf,
          double * const sf
)
{
    int iLocFace = blockIdx.x * blockDim.x + threadIdx.x;
    int facei = beginFace + iLocFace;
    if (facei < endFace)
    {
        sf[iLocFace] = 0.;
        for (int cmpt = 0; cmpt < nComps; ++cmpt)
        {
            sf[iLocFace] += Sf[cmpt + facei*3] * vf[cmpt + iLocFace*nComps];
        }
    }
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
        SfdOwn = fabs(SfdOwn);
        SfdNei = fabs(SfdNei);
        if (fabs(SfdOwn + SfdNei) > 1.0e-12)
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

__global__
void computeNonOrthoDeltaCoeffs_internalCells_kernel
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
    // Computation
    int iFace = blockIdx.x * blockDim.x + threadIdx.x;
    if (iFace < nInternalFaces)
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
    }
    return;
}

__global__
void computeNonOrthoDeltaCoeffs_boundaryCells_kernel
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
    // Computation
    int iLocFace = blockIdx.x * blockDim.x + threadIdx.x;
    int iFace = beginFace + iLocFace;
    if (iFace < endFace)
    {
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
    }
    return;
}

__global__
void computeNonOrthoDeltaCoeffs_internalCells_kernel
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
    // Computation
    int iFace = blockIdx.x * blockDim.x + threadIdx.x;
    if (iFace < nInternalFaces)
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
    }
    return;
}

__global__
void computeNonOrthoDeltaCoeffs_boundaryCells_kernel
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
    // Computation
    int iLocFace = blockIdx.x * blockDim.x + threadIdx.x;
    int iFace = beginFace + iLocFace;
    if (iFace < endFace)
    {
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
    }
    return;
}

// * * * * * * * * * * * * * *  Wrapper functions * * * * * * * * * * * * * * //

template <int nComps>
void cudaKernels::interpolateInternal
(
    const int            nInternalFaces,
    const int *    const owner,
    const int *    const neighbour,
    const double * const vf,
    const double * const weights,
          double * const sf
)
{
    int numBlocks       = nInternalFaces / NUM_THREADS_PER_BLOCK + 1;
    cudaInterpolateInternal<nComps><<<numBlocks, NUM_THREADS_PER_BLOCK>>>
    (
        nInternalFaces,
        owner,
        neighbour,
        vf,
        weights,
        sf
    );
    CHECK_LAST_CUDA_ERROR();
    return;
}

template <int nComps>
void cudaKernels::interpolateBoundary
(
    const int            beginFace,
    const int            endFace,
    const double * const vf,
          double * const sf
)
{
    int numBlocks       = (endFace - beginFace + 1) / NUM_THREADS_PER_BLOCK + 1;
    cudaInterpolateBoundary<nComps><<<numBlocks, NUM_THREADS_PER_BLOCK>>>
    (
        beginFace,
        endFace,
        vf,
        sf
    );
    CHECK_LAST_CUDA_ERROR();
    return;
}

template <int nComps>
void cudaKernels::copyInternalToBoundary
(
    const int            beginFace,
    const int            endFace,
    const int    * const owner,
    const double * const vf,
          double * const sf
)
{
    int numBlocks       = (endFace - beginFace + 1) / NUM_THREADS_PER_BLOCK + 1;
    cudaCopyInternalToBoundary<nComps><<<numBlocks, NUM_THREADS_PER_BLOCK>>>
    (
        beginFace,
        endFace,
        owner,
        vf,
        sf
    );
    CHECK_LAST_CUDA_ERROR();
    return;
}

template <int nComps>
void cudaKernels::dotInterpolateInternal
(
    const int            nInternalFaces,
    const int *    const owner,
    const int *    const neighbour,
    const double * const Sf,
    const double * const vf,
    const double * const weights,
          double * const sf
)
{
    int numBlocks       = nInternalFaces / NUM_THREADS_PER_BLOCK + 1;
    cudaDotInterpolateInternal<nComps><<<numBlocks, NUM_THREADS_PER_BLOCK>>>
    (
        nInternalFaces,
        owner,
        neighbour,
        Sf,
        vf,
        weights,
        sf
    );
    CHECK_LAST_CUDA_ERROR();
    return;
}

template <int nComps>
void cudaKernels::dotInterpolateBoundary
(
    const int            beginFace,
    const int            endFace,
    const double * const Sf,
    const double * const vf,
          double * const sf
)
{
    int numBlocks       = (endFace - beginFace + 1) / NUM_THREADS_PER_BLOCK + 1;
    cudaDotInterpolateBoundary<nComps><<<numBlocks, NUM_THREADS_PER_BLOCK>>>
    (
        beginFace,
        endFace,
        Sf,
        vf,
        sf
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
    int numBlocks       = nInternalFaces / NUM_THREADS_PER_BLOCK + 1;
    computeNonOrthoDeltaCoeffs_internalCells_kernel<<<numBlocks, NUM_THREADS_PER_BLOCK>>>
    (
        nInternalFaces,
        owners,
        neighs,
        C,
        Sf,
        magSf,
        nonOrthoDeltaCoeffs
    );
    CHECK_LAST_CUDA_ERROR();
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
    int numBlocks       = (endFace - beginFace + 1) / NUM_THREADS_PER_BLOCK + 1;
    computeNonOrthoDeltaCoeffs_boundaryCells_kernel<<<numBlocks, NUM_THREADS_PER_BLOCK>>>
    (
        beginFace,
        endFace,
        owners,
        C,
        Cf,
        Sf,
        magSf,
        nonOrthoDeltaCoeffs
    );
    CHECK_LAST_CUDA_ERROR();
    return;
}

// ************************************************************************* //
// Explicit instantations

template void cudaKernels::interpolateInternal<1>
(
    const int            nInternalFaces,
    const int *    const owner,
    const int *    const neighbour,
    const double * const vf,
    const double * const weights,
          double * const sf
);

template void cudaKernels::interpolateInternal<3>
(
    const int            nInternalFaces,
    const int *    const owner,
    const int *    const neighbour,
    const double * const vf,
    const double * const weights,
          double * const sf
);

template void cudaKernels::interpolateBoundary<1>
(
    const int            beginFace,
    const int            endFace,
    const double * const vf,
          double * const sf
);

template void cudaKernels::interpolateBoundary<3>
(
    const int            beginFace,
    const int            endFace,
    const double * const vf,
          double * const sf
);

template void cudaKernels::copyInternalToBoundary<1>
(
    const int            beginFace,
    const int            endFace,
    const int    * const owner,
    const double * const vf,
          double * const sf
);

template void cudaKernels::copyInternalToBoundary<3>
(
    const int            beginFace,
    const int            endFace,
    const int    * const owner,
    const double * const vf,
          double * const sf
);

template void cudaKernels::copyInternalToBoundary<9>
(
    const int            beginFace,
    const int            endFace,
    const int    * const owner,
    const double * const vf,
          double * const sf
);

// -----

template void cudaKernels::dotInterpolateInternal<1>
(
    const int            nInternalFaces,
    const int *    const owner,
    const int *    const neighbour,
    const double * const Sf,
    const double * const vf,
    const double * const weights,
          double * const sf
);

template void cudaKernels::dotInterpolateInternal<3>
(
    const int            nInternalFaces,
    const int *    const owner,
    const int *    const neighbour,
    const double * const Sf,
    const double * const vf,
    const double * const weights,
          double * const sf
);

template void cudaKernels::dotInterpolateBoundary<1>
(
    const int            beginFace,
    const int            endFace,
    const double * const Sf,
    const double * const vf,
          double * const sf
);

template void cudaKernels::dotInterpolateBoundary<3>
(
    const int            beginFace,
    const int            endFace,
    const double * const Sf,
    const double * const vf,
          double * const sf
);

// -----

template __global__ void cudaInterpolateInternal<1>
(
    const int            nInternalFaces,
    const int *    const owner,
    const int *    const neighbour,
    const double * const vf,
    const double * const weights,
          double * const sf
);

template __global__ void cudaInterpolateInternal<3>
(
    const int            nInternalFaces,
    const int *    const owner,
    const int *    const neighbour,
    const double * const vf,
    const double * const weights,
          double * const sf
);

template __global__ void cudaInterpolateBoundary<1>
(
    const int            beginFace,
    const int            endFace,
    const double * const vf,
          double * const sf
);

template __global__ void cudaInterpolateBoundary<3>
(
    const int            beginFace,
    const int            endFace,
    const double * const vf,
          double * const sf
);

// -----

template __global__ void cudaDotInterpolateInternal<1>
(
    const int            nInternalFaces,
    const int *    const owner,
    const int *    const neighbour,
    const double * const Sf,
    const double * const vf,
    const double * const weights,
          double * const sf
);

template __global__ void cudaDotInterpolateInternal<3>
(
    const int            nInternalFaces,
    const int *    const owner,
    const int *    const neighbour,
    const double * const Sf,
    const double * const vf,
    const double * const weights,
          double * const sf
);

template __global__ void cudaDotInterpolateBoundary<1>
(
    const int            beginFace,
    const int            endFace,
    const double * const Sf,
    const double * const vf,
          double * const sf
);

template __global__ void cudaDotInterpolateBoundary<3>
(
    const int            beginFace,
    const int            endFace,
    const double * const Sf,
    const double * const vf,
          double * const sf
);

// ************************************************************************* //
#endif

// ************************************************************************* //

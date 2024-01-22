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


// ************************************************************************* //

#include "cudaSurfaceInterpolationScheme.cuh"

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

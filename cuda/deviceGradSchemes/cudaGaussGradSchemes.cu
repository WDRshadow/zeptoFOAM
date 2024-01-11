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

#include "cudaGaussGradSchemes.cuh"

// * * * * * * * * * * * * * * * * CUDA Kernels  * * * * * * * * * * * * * * //

template<int nComps>
__global__
void cudaComputeGaussGradInternal
(
    const int            nInternalFaces,
    const int *    const owner,
    const int *    const neighbour,
    const double * const Sf,
    const double * const sf,
          double * const gGrad
)
{
    int facei = blockIdx.x * blockDim.x + threadIdx.x;
    if (facei < nInternalFaces)
    {
        // Get the indices of the previous and the next cell
        int own = owner[facei];
        int nei = neighbour[facei];

        double Sfssf[3*nComps];
        for(int cmpt=0; cmpt < nComps; ++cmpt)
        {
            Sfssf[3*cmpt + 0] = sf[facei + cmpt] * Sf[facei];
            Sfssf[3*cmpt + 1] = sf[facei + cmpt] * Sf[facei + 1];
            Sfssf[3*cmpt + 2] = sf[facei + cmpt] * Sf[facei + 2];
        }

        for(int cmpt=0; cmpt < nComps; ++cmpt)
        {
            atomicAdd(&gGrad[3*cmpt +     3*nComps*own], Sfssf[3*cmpt + 0]);
            atomicAdd(&gGrad[3*cmpt + 1 + 3*nComps*own], Sfssf[3*cmpt + 1]);
            atomicAdd(&gGrad[3*cmpt + 2 + 3*nComps*own], Sfssf[3*cmpt + 2]);

            atomicAdd(&gGrad[3*cmpt +     3*nComps*nei], -Sfssf[3*cmpt + 0]);
            atomicAdd(&gGrad[3*cmpt + 1 + 3*nComps*nei], -Sfssf[3*cmpt + 1]);
            atomicAdd(&gGrad[3*cmpt + 2 + 3*nComps*nei], -Sfssf[3*cmpt + 2]);
        }
    }
}


template<int nComps>
__global__
void cudaComputeGaussGradBoundary
(
    const int            beginFace,
    const int            endFace,
    const int *    const owner,
    const double * const Sf,
    const double * const sf,
          double * const gGrad
)
{
    int iLocFace = blockIdx.x * blockDim.x + threadIdx.x;
    int facei = beginFace + iLocFace;
    if (facei < endFace)
    {
        // Extract indices
        int own = owner[facei];

        double Sfssf[3*nComps];
        for(int cmpt=0; cmpt < nComps; ++cmpt)
        {
            Sfssf[3*cmpt + 0] = sf[iLocFace + cmpt] * Sf[facei];
            Sfssf[3*cmpt + 1] = sf[iLocFace + cmpt] * Sf[facei + 1];
            Sfssf[3*cmpt + 2] = sf[iLocFace + cmpt] * Sf[facei + 2];
        }

        for(int cmpt=0; cmpt < nComps; ++cmpt)
        {
            atomicAdd(&gGrad[3*cmpt +     3*nComps*own], Sfssf[3*cmpt + 0]);
            atomicAdd(&gGrad[3*cmpt + 1 + 3*nComps*own], Sfssf[3*cmpt + 1]);
            atomicAdd(&gGrad[3*cmpt + 2 + 3*nComps*own], Sfssf[3*cmpt + 2]);
        }
    }
}

// * * * * * * * * * * * * * *  Wrapper functions * * * * * * * * * * * * * * //

template <int nComps>
void cudaKernels::computeGaussGradInternal
(
    const int            nInternalFaces,
    const int *    const owner,
    const int *    const neighbour,
    const double * const Sf,
    const double * const sf,
          double * const gGrad
)
{
    int numBlocks       = nInternalFaces / NUM_THREADS_PER_BLOCK + 1;
    cudaComputeGaussGradInternal<nComps><<<numBlocks, NUM_THREADS_PER_BLOCK>>>
    (
        nInternalFaces,
        owner,
        neighbour,
        Sf,
        sf,
        gGrad
    );
    CHECK_LAST_CUDA_ERROR();
    return;
}

template <int nComps>
void cudaKernels::computeGaussGradBoundary
(
    const int            beginFace,
    const int            endFace,
    const int *    const owner,
    const double * const Sf,
    const double * const sf,
          double * const gGrad
)
{
    int numBlocks       = (endFace - beginFace + 1) / NUM_THREADS_PER_BLOCK + 1;
    cudaComputeGaussGradBoundary<nComps><<<numBlocks, NUM_THREADS_PER_BLOCK>>>
    (
        beginFace,
        endFace,
        owner,
        Sf,
        sf,
        gGrad
    );
    CHECK_LAST_CUDA_ERROR();
    return;
}

// ************************************************************************* //
// Explicit instantation

template __global__ void cudaComputeGaussGradInternal<1>
(
    const int            nInternalFaces,
    const int *    const owner,
    const int *    const neighbour,
    const double * const Sf,
    const double * const sf,
          double * const gGrad
);

template __global__ void cudaComputeGaussGradBoundary<1>
(
    const int            beginFace,
    const int            endFace,
    const int *    const owner,
    const double * const Sf,
    const double * const sf,
          double * const gGrad
);

template void cudaKernels::computeGaussGradInternal<1>
(
    const int            nInternalFaces,
    const int *    const owner,
    const int *    const neighbour,
    const double * const Sf,
    const double * const sf,
          double * const gGrad
);

template void cudaKernels::computeGaussGradBoundary<1>
(
    const int            beginFace,
    const int            endFace,
    const int *    const owner,
    const double * const Sf,
    const double * const sf,
          double * const gGrad
);

// ************************************************************************* //
#endif

// ************************************************************************* //

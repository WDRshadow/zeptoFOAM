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

#include "cudaFields.cuh"
#include <cstdio>

// * * * * * * * * * * * * * * * * CUDA Kernels  * * * * * * * * * * * * * * //

template<int nComps>
__global__
void cudaDot
(
    const int            size,
    const double * const fldX,
    const double * const fldY,
          double * const result
)
{
    __shared__ double temp[NUM_THREADS_PER_BLOCK];
    int iCell    = blockIdx.x * blockDim.x + threadIdx.x;
    int iCellLoc = threadIdx.x;
    if (iCell < size*nComps)
    {
        temp[iCellLoc] = fldX[iCell]*fldY[iCell];

        __syncthreads();

        if (iCellLoc == 0)
        {
            double sum = 0;
            for (int iThread = 0; iThread < NUM_THREADS_PER_BLOCK; ++iThread)
            {
                sum += temp[iThread];
            }
            atomicAdd(result, sum);
        }
    }
}


template<int nComps>
__global__
void cudaAxpy
(
    const int            size,
    const double         alpha,
    const double * const fldX,
          double * const fldY
)
{
    int iCell = blockIdx.x * blockDim.x + threadIdx.x;
    if (iCell < size*nComps)
    {
        fldY[iCell] += alpha * fldX[iCell];
    }
}

template<int nComps>
__global__
void cudaAypx
(
    const int            size,
    const double         beta,
    const double * const fldX,
          double * const fldY
)
{
    int iCell = blockIdx.x * blockDim.x + threadIdx.x;
    if (iCell < size*nComps)
    {
        fldY[iCell] *= beta;
        fldY[iCell] += fldX[iCell];
    }
}

template<int nComps>
__global__
void cudaComponent
(
    const int            direction,
    const int            size,
    const double * const src,
          double * const dest
)
{
    int iCell    = blockIdx.x * blockDim.x + threadIdx.x;
    if (iCell < size*nComps)
    {
        dest[iCell] = src[nComps*iCell+direction];
    }
}

template<int nComps>
__global__
void cudaNormL1
(
    const int            size,
    const double * const fld,
          double * const result
)
{
    __shared__ double temp[NUM_THREADS_PER_BLOCK];
    int iCell    = blockIdx.x * blockDim.x + threadIdx.x;
    int iCellLoc = threadIdx.x;
    if (iCell < size*nComps)
    {
        temp[iCellLoc] = std::abs(fld[iCell]);

        __syncthreads();

        if (iCellLoc == 0)
        {
            double sum = 0;
            for (int iThread = 0; iThread < NUM_THREADS_PER_BLOCK; ++iThread)
            {
                sum += temp[iThread];
            }
            atomicAdd(result, sum);
        }
    }
}

template<int nComps>
__global__
void cudaAverage
(
    const int            size,
    const double * const fld,
          double * const result
)
{
    double nMinusOne = 1.0 / ((double) size);
    __shared__ double temp[NUM_THREADS_PER_BLOCK*nComps];
    int iCell    = blockIdx.x * blockDim.x + threadIdx.x;
    int iCellLoc = threadIdx.x;
    if (iCell < size)
    {
        for (int iComp = 0; iComp < nComps; ++iComp)
        {
            temp[nComps*iCellLoc+iComp] = fld[nComps*iCell+iComp];
            __syncthreads();
        }
        if (iCellLoc == 0)
        {
            double sum[nComps];
            for (int iComp = 0; iComp < nComps; ++iComp)
            {
                sum[iComp] = 0.0;
            }
            for (int iThread = 0; iThread < NUM_THREADS_PER_BLOCK; ++iThread)
            {
                for (int iComp = 0; iComp < nComps; ++iComp)
                {
                    sum[iComp] += temp[nComps*iThread+iComp];
                }
            }
            for (int iComp = 0; iComp < nComps; ++iComp)
            {
                atomicAdd(&result[iComp], sum[iComp]);
                result[iComp] *= nMinusOne;
            }
        }
    }
}

// * * * * * * * * * * * * * *  Wrapper functions * * * * * * * * * * * * * * //

template<int nComps>
void cudaKernels::dot
(
    const int            size,
    const double * const fldX,
    const double * const fldY,
          double * const result
)
{
    int numBlocks = size*nComps / NUM_THREADS_PER_BLOCK + 1;
    cudaDot<nComps><<<numBlocks, NUM_THREADS_PER_BLOCK>>>
    (
        size,
        fldX,
        fldY,
        result
    );
}

template<int nComps>
void cudaKernels::axpy
(
    const int            size,
    const double         alpha,
    const double * const fldX,
          double * const fldY
)
{
    int numBlocks = size*nComps / NUM_THREADS_PER_BLOCK + 1;
    cudaAxpy<nComps><<<numBlocks, NUM_THREADS_PER_BLOCK>>>
    (
        size,
        alpha,
        fldX,
        fldY
    );
    return;
}

template<int nComps>
void cudaKernels::aypx
(
    const int            size,
    const double         beta,
    const double * const fldX,
          double * const fldY
)
{
    int numBlocks = size*nComps / NUM_THREADS_PER_BLOCK + 1;
    cudaAypx<nComps><<<numBlocks, NUM_THREADS_PER_BLOCK>>>
    (
        size,
        beta,
        fldX,
        fldY
    );
    return;
}

template<int nComps>
void cudaKernels::component
(
    const int            direction,
    const int            size,
    const double * const src,
          double * const dest
)
{
    int numBlocks = size*nComps / NUM_THREADS_PER_BLOCK + 1;
    cudaComponent<nComps><<<numBlocks, NUM_THREADS_PER_BLOCK>>>
    (
        direction,
        size,
        src,
        dest
    );
    return;
}

template<int nComps>
void cudaKernels::normL1
(
    const int            size,
    const double * const fld,
          double * const result
)
{
    int numBlocks = size*nComps / NUM_THREADS_PER_BLOCK + 1;
    cudaNormL1<nComps><<<numBlocks, NUM_THREADS_PER_BLOCK>>>
    (
        size,
        fld,
        result
    );
    return;
}

template<int nComps>
void cudaKernels::average
(
    const int            size,
    const double * const fld,
          double * const result
)
{
    int numBlocks = size / NUM_THREADS_PER_BLOCK + 1;
    cudaAverage<nComps><<<numBlocks, NUM_THREADS_PER_BLOCK>>>
    (
        size,
        fld,
        result
    );
    return;
}

// * * * * * * * * * * * *  Explicit instantiations * * * * * * * * * * * *  //

template void cudaKernels::dot<1>
(
    const int            size,
    const double * const fldX,
    const double * const fldY,
          double * const result
);

template void cudaKernels::dot<3>
(
    const int            size,
    const double * const fldX,
    const double * const fldY,
          double * const result
);

template void cudaKernels::axpy<1>
(
    const int            size,
    const double         alpha,
    const double * const fldX,
          double * const fldY
);

template void cudaKernels::axpy<3>
(
    const int            size,
    const double         alpha,
    const double * const fldX,
          double * const fldY
);

template void cudaKernels::aypx<1>
(
    const int            size,
    const double         beta,
    const double * const fldX,
          double * const fldY
);

template void cudaKernels::aypx<3>
(
    const int            size,
    const double         beta,
    const double * const fldX,
          double * const fldY
);

template void cudaKernels::component<1>
(
    const int            direction,
    const int            size,
    const double * const src,
          double * const dest
);

template void cudaKernels::component<3>
(
    const int            direction,
    const int            size,
    const double * const src,
          double * const dest
);

template void cudaKernels::normL1<1>
(
    const int            size,
    const double * const fld,
          double * const result
);

template void cudaKernels::normL1<3>
(
    const int            size,
    const double * const fld,
          double * const result
);

template void cudaKernels::average<1>
(
    const int            size,
    const double * const fld,
          double * const result
);

template void cudaKernels::average<3>
(
    const int            size,
    const double * const fld,
          double * const result
);

// ************************************************************************* //
#endif

// ************************************************************************* //

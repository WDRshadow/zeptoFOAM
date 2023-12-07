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
void cudaDot_kernel
(
    const int size,
    const double* fldX,
    const double* fldY,
    double* result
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
void cudaAxpy_kernel
(
    const int size,
    const double alpha,
    const double * const x,
    double * const y
)
{
    int iCell = blockIdx.x * blockDim.x + threadIdx.x;
    if (iCell < size*nComps)
    {
        y[iCell] += alpha * x[iCell];
    }
}

template<int nComps>
__global__
void cudaAypx_kernel
(
    const int size,
    const double beta,
    const double * const x,
    double * const y
)
{
    int iCell = blockIdx.x * blockDim.x + threadIdx.x;
    if (iCell < size*nComps)
    {
        y[iCell] *= beta;
        y[iCell] += x[iCell];
    }
}

template<int nComps>
__global__
void cudaComponent_kernel
(
    const int direction,
    const int size,
    const double* src,
    double* dest
)
{
    int iCell    = blockIdx.x * blockDim.x + threadIdx.x;
    if (iCell < size*nComps)
    {
        dest[iCell] = src[nComps*iCell+direction];
    }
}

// * * * * * * * * * * * * * *  Wrapper functions * * * * * * * * * * * * * * //

template<int nComps>
void cudaKernels::cudaDot
(
    const int size,
    const double* fldX,
    const double* fldY,
          double* result
)
{
    int numBlocks = size*nComps / NUM_THREADS_PER_BLOCK + 1;
    cudaDot_kernel<nComps><<<numBlocks, NUM_THREADS_PER_BLOCK>>>
    (
        size,
        fldX,
        fldY,
        result
    );
}

template<int nComps>
void cudaKernels::cudaAxpy
(
    const int size,
    const double alpha,
    const double * const x,
    double * const y
)
{
    int numBlocks = size*nComps / NUM_THREADS_PER_BLOCK + 1;
    cudaAxpy_kernel<nComps><<<numBlocks, NUM_THREADS_PER_BLOCK>>>
    (
        size,
        alpha,
        x,
        y
    );
    return;
}

template<int nComps>
void cudaKernels::cudaAypx
(
    const int size,
    const double beta,
    const double * const x,
    double * const y
)
{
    int numBlocks = size*nComps / NUM_THREADS_PER_BLOCK + 1;
    cudaAypx_kernel<nComps><<<numBlocks, NUM_THREADS_PER_BLOCK>>>
    (
        size,
        beta,
        x,
        y
    );
    return;
}

template<int nComps>
void cudaKernels::cudaComponent
(
    const int direction,
    const int size,
    const double* src,
    double* dest
)
{
    int numBlocks = size*nComps / NUM_THREADS_PER_BLOCK + 1;
    cudaComponent_kernel<nComps><<<numBlocks, NUM_THREADS_PER_BLOCK>>>
    (
        direction,
        size,
        src,
        dest
    );
    return;
}

// * * * * * * * * * * * *  Explicit instantiations * * * * * * * * * * * *  //

template void cudaKernels::cudaDot<1>
(
    const int size,
    const double* fldX,
    const double* fldY,
          double* result
);

template void cudaKernels::cudaDot<3>
(
    const int size,
    const double* fldX,
    const double* fldY,
          double* result
);

template void cudaKernels::cudaAxpy<1>
(
    const int size,
    const double alpha,
    const double * const x,
    double * const y
);

template void cudaKernels::cudaAxpy<3>
(
    const int size,
    const double alpha,
    const double * const x,
    double * const y
);

template void cudaKernels::cudaAypx<1>
(
    const int size,
    const double beta,
    const double * const x,
    double * const y
);

template void cudaKernels::cudaAypx<3>
(
    const int size,
    const double beta,
    const double * const x,
    double * const y
);

template void cudaKernels::cudaComponent<1>
(
    const int direction,
    const int size,
    const double* src,
    double* dest
);

template void cudaKernels::cudaComponent<3>
(
    const int direction,
    const int size,
    const double* src,
    double* dest
);

// ************************************************************************* //
#endif

// ************************************************************************* //

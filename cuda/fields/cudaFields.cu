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
void cudaComputeDot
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
void cudaComputeAxpy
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
void cudaComputeAypx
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
void cudaExtractComponent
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
void cudaReplaceComponent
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
        dest[nComps*iCell+direction] = src[iCell];
    }
    return;
}

template<int nComps>
__global__
void cudaComputeNormL1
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
void cudaComputeAverage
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

template <int nComps>
__global__
void cudaComputeUnarySumField
(
    const int            size,
    const double * const fld,
          double * const result
)
{
    int iCell = blockIdx.x * blockDim.x + threadIdx.x;
    if (iCell < size*nComps)
    {
        result[iCell] += fld[iCell];
    }
}

template <int nComps>
__global__
void cudaComputeUnarySubtractionField
(
    const int            size,
    const double * const fld,
          double * const result
)
{
    int iCell = blockIdx.x * blockDim.x + threadIdx.x;
    if (iCell < size*nComps)
    {
        result[iCell] -= fld[iCell];
    }
}

template<int nComps>
__global__
void cudaKernels::cudaComputeUnaryProductField
(
    const int            size,
    const double * const fld,
          double * const result
)
{
    int iCell = blockIdx.x * blockDim.x + threadIdx.x;
    if (iCell < size*nComps)
    {
        result[iCell] *= fld[iCell];
    }
}

template<int nComps>
__global__
void cudaKernels::cudaComputeUnaryDivisionField
(
    const int            size,
    const double * const fld,
          double * const result
)
{
    int iCell = blockIdx.x * blockDim.x + threadIdx.x;
    if (iCell < size*nComps)
    {
        result[iCell] /= fld[iCell];
    }

}

template<int nComps>
__global__
void cudaKernels::cudaComputeOffset
(
    const int            size,
    const double * const offset,
          double * const result
)
{
    int iCell = blockIdx.x * blockDim.x + threadIdx.x;
    if (iCell < size)
    {
        for (int iComp = 0; iComp < nComps; ++iComp)
        {
            result[iComp + nComps*iCell] += offset[iComp];
        }
    }
}

template <int nComps>
__global__
void cudacomputeScaling
(
    const int            size,
    const double         scalingFactor,
          double * const result
)
{
    int iCell = blockIdx.x * blockDim.x + threadIdx.x;
    if (iCell < size*nComps)
    {
        result[iCell] *= scalingFactor;
    }
}

// * * * * * * * * * * * * * *  Wrapper functions * * * * * * * * * * * * * * //

template<int nComps>
void cudaKernels::computeDot
(
    const int            size,
    const double * const fldX,
    const double * const fldY,
          double * const result
)
{
    int numBlocks = size*nComps / NUM_THREADS_PER_BLOCK + 1;
    cudaComputeDot<nComps><<<numBlocks, NUM_THREADS_PER_BLOCK>>>
    (
        size,
        fldX,
        fldY,
        result
    );
}

template<int nComps>
void cudaKernels::computeAxpy
(
    const int            size,
    const double         alpha,
    const double * const fldX,
          double * const fldY
)
{
    int numBlocks = size*nComps / NUM_THREADS_PER_BLOCK + 1;
    cudaComputeAxpy<nComps><<<numBlocks, NUM_THREADS_PER_BLOCK>>>
    (
        size,
        alpha,
        fldX,
        fldY
    );
    return;
}

template<int nComps>
void cudaKernels::computeAypx
(
    const int            size,
    const double         beta,
    const double * const fldX,
          double * const fldY
)
{
    int numBlocks = size*nComps / NUM_THREADS_PER_BLOCK + 1;
    cudaComputeAypx<nComps><<<numBlocks, NUM_THREADS_PER_BLOCK>>>
    (
        size,
        beta,
        fldX,
        fldY
    );
    return;
}

template<int nComps>
void cudaKernels::extractComponent
(
    const int            direction,
    const int            size,
    const double * const src,
          double * const dest
)
{
    int numBlocks = size*nComps / NUM_THREADS_PER_BLOCK + 1;
    cudaExtractComponent<nComps><<<numBlocks, NUM_THREADS_PER_BLOCK>>>
    (
        direction,
        size,
        src,
        dest
    );
    return;
}

template<int nComps>
void cudaKernels::replaceComponent
(
    const int            direction,
    const int            size,
    const double * const src,
          double * const dest
)
{
    int numBlocks = size*nComps / NUM_THREADS_PER_BLOCK + 1;
    cudaReplaceComponent<nComps><<<numBlocks, NUM_THREADS_PER_BLOCK>>>
    (
        direction,
        size,
        src,
        dest
    );
    return;
}

template<int nComps>
void cudaKernels::computeNormL1
(
    const int            size,
    const double * const fld,
          double * const result
)
{
    int numBlocks = size*nComps / NUM_THREADS_PER_BLOCK + 1;
    cudaComputeNormL1<nComps><<<numBlocks, NUM_THREADS_PER_BLOCK>>>
    (
        size,
        fld,
        result
    );
    return;
}

template<int nComps>
void cudaKernels::computeAverage
(
    const int            size,
    const double * const fld,
          double * const result
)
{
    int numBlocks = size / NUM_THREADS_PER_BLOCK + 1;
    cudaComputeAverage<nComps><<<numBlocks, NUM_THREADS_PER_BLOCK>>>
    (
        size,
        fld,
        result
    );
    return;
}


template <int nComps>
void cudaKernels::computeUnarySumField
(
    const int            size,
    const double * const fld,
          double * const result
)
{
    int numBlocks = size*nComps / NUM_THREADS_PER_BLOCK + 1;
    cudaComputeUnarySumField<nComps><<<numBlocks, NUM_THREADS_PER_BLOCK>>>
    (
        size,
        fld,
        result
    );
    return;
}

template <int nComps>
void cudaKernels::computeUnarySubtractionField
(
    const int            size,
    const double * const fld,
          double * const result
)
{
    int numBlocks = size*nComps / NUM_THREADS_PER_BLOCK + 1;
    cudaComputeUnarySubtractionField<nComps><<<numBlocks, NUM_THREADS_PER_BLOCK>>>
    (
        size,
        fld,
        result
    );
    return;
}

template<int nComps>
void cudaKernels::computeUnaryProductField
(
    const int            size,
    const double * const fld,
          double * const result
)
{
    int numBlocks = size*nComps / NUM_THREADS_PER_BLOCK + 1;
    cudaComputeUnaryProductField<nComps><<<numBlocks, NUM_THREADS_PER_BLOCK>>>
    (
        size,
        fld,
        result
    );
    return;
}

template<int nComps>
void cudaKernels::computeUnaryDivisionField
(
    const int            size,
    const double * const fld,
          double * const result
)
{
    int numBlocks = size*nComps / NUM_THREADS_PER_BLOCK + 1;
    cudaComputeUnaryDivisionField<nComps><<<numBlocks, NUM_THREADS_PER_BLOCK>>>
    (
        size,
        fld,
        result
    );
    return;
}

template<int nComps>
void cudaKernels::computeOffset
(
    const int            size,
    const double * const offset,
          double * const result
)
{
    int numBlocks = size / NUM_THREADS_PER_BLOCK + 1;
    cudaComputeOffset<nComps><<<numBlocks, NUM_THREADS_PER_BLOCK>>>
    (
        size,
        offset,
        result
    );
    return;
}

template <int nComps>
void cudaKernels::computeScaling
(
    const int            size,
    const double         scalingFactor,
          double * const result
)
{
    int numBlocks = size*nComps / NUM_THREADS_PER_BLOCK + 1;
    cudacomputeScaling<nComps><<<numBlocks, NUM_THREADS_PER_BLOCK>>>
    (
        size,
        scalingFactor,
        result
    );
    return;
}

// * * * * * * * * * * * *  Explicit instantiations * * * * * * * * * * * *  //

template void cudaKernels::computeDot<1>
(
    const int            size,
    const double * const fldX,
    const double * const fldY,
          double * const result
);

template void cudaKernels::computeDot<3>
(
    const int            size,
    const double * const fldX,
    const double * const fldY,
          double * const result
);

template void cudaKernels::computeAxpy<1>
(
    const int            size,
    const double         alpha,
    const double * const fldX,
          double * const fldY
);

template void cudaKernels::computeAxpy<3>
(
    const int            size,
    const double         alpha,
    const double * const fldX,
          double * const fldY
);

template void cudaKernels::computeAypx<1>
(
    const int            size,
    const double         beta,
    const double * const fldX,
          double * const fldY
);

template void cudaKernels::computeAypx<3>
(
    const int            size,
    const double         beta,
    const double * const fldX,
          double * const fldY
);

template void cudaKernels::extractComponent<1>
(
    const int            direction,
    const int            size,
    const double * const src,
          double * const dest
);

template void cudaKernels::extractComponent<3>
(
    const int            direction,
    const int            size,
    const double * const src,
          double * const dest
);

template void cudaKernels::replaceComponent<1>
(
    const int            direction,
    const int            size,
    const double * const src,
          double * const dest
);

template void cudaKernels::replaceComponent<3>
(
    const int            direction,
    const int            size,
    const double * const src,
          double * const dest
);

template void cudaKernels::computeNormL1<1>
(
    const int            size,
    const double * const fld,
          double * const result
);

template void cudaKernels::computeNormL1<3>
(
    const int            size,
    const double * const fld,
          double * const result
);

template void cudaKernels::computeAverage<1>
(
    const int            size,
    const double * const fld,
          double * const result
);

template void cudaKernels::computeAverage<3>
(
    const int            size,
    const double * const fld,
          double * const result
);

template void cudaKernels::computeUnarySumField<1>
(
    const int            size,
    const double * const fld,
          double * const result
);

template void cudaKernels::computeUnarySumField<3>
(
    const int            size,
    const double * const fld,
          double * const result
);

template void cudaKernels::computeUnarySubtractionField<1>
(
    const int            size,
    const double * const fld,
          double * const result
);

template void cudaKernels::computeUnarySubtractionField<3>
(
    const int            size,
    const double * const fld,
          double * const result
);

template void cudaKernels::computeUnaryProductField<1>
(
    const int            size,
    const double * const fld,
          double * const result
);

template void cudaKernels::computeUnaryProductField<3>
(
    const int            size,
    const double * const fld,
          double * const result
);

template void cudaKernels::computeUnaryDivisionField<1>
(
    const int            size,
    const double * const fld,
          double * const result
);

template void cudaKernels::computeUnaryDivisionField<3>
(
    const int            size,
    const double * const fld,
          double * const result
);

template void cudaKernels::computeOffset<1>
(
    const int            size,
    const double * const offset,
            double * const result
);

template void cudaKernels::computeOffset<3>
(
    const int            size,
    const double * const offset,
            double * const result
);

template void cudaKernels::computeScaling<1>
(
    const int            size,
    const double         scalingFactor,
          double * const result
);

template void cudaKernels::computeScaling<3>
(
    const int            size,
    const double         scalingFactor,
          double * const result
);

// ************************************************************************* //
#endif

// ************************************************************************* //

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

#include <cmath>

#include "kernels.H"
#include "zero.H"
#include "global.cuh"

#include "cudaFieldExecutor.H"
#include "deviceField.H"

// * * * * * * * * * * * * * * * * CUDA Kernels  * * * * * * * * * * * * * * //

template<int nComps>
__global__
void cudaNegate
(
    const int            size,
          double * const fld
)
{
    int i = blockIdx.x * blockDim.x + threadIdx.x;
    if (i < size*nComps)
    {
        fld[i] = -fld[i];
    }
}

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
    int celli    = blockIdx.x * blockDim.x + threadIdx.x;
    int celliLoc = threadIdx.x;
    temp[celliLoc] = 0.0;
    if (celli < size*nComps)
    {
        temp[celliLoc] = fldX[celli]*fldY[celli];

        __syncthreads();

        if (celliLoc == 0)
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
    int celli = blockIdx.x * blockDim.x + threadIdx.x;
    if (celli < size*nComps)
    {
        fldY[celli] += alpha*fldX[celli];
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
    int celli = blockIdx.x * blockDim.x + threadIdx.x;
    if (celli < size*nComps)
    {
        fldY[celli] *= beta;
        fldY[celli] += fldX[celli];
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
    int celli    = blockIdx.x * blockDim.x + threadIdx.x;
    if (celli < size)
    {
        dest[celli] = src[nComps*celli + direction];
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
    int celli    = blockIdx.x * blockDim.x + threadIdx.x;
    if (celli < size)
    {
        dest[nComps*celli + direction] = src[celli];
    }
}

template<int nComps>
__global__
void cudaReplaceComponent
(
    const int            direction,
    const int            size,
    const double         value,
          double * const dest
)
{
    int celli    = blockIdx.x * blockDim.x + threadIdx.x;
    if (celli < size)
    {
        dest[nComps*celli + direction] = value;
    }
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
    int celli    = blockIdx.x * blockDim.x + threadIdx.x;
    int celliLoc = threadIdx.x;
    temp[celliLoc] = 0.0;
    if (celli < size*nComps)
    {
        temp[celliLoc] = fabs(fld[celli]);

        __syncthreads();

        if (celliLoc == 0)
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
void cudaComputeSum
(
    const int            size,
    const double * const fld,
          double * const result
)
{
    __shared__ double temp[NUM_THREADS_PER_BLOCK*nComps];
    int celli    = blockIdx.x * blockDim.x + threadIdx.x;
    int celliLoc = threadIdx.x;
    temp[celliLoc] = 0.0;
    
    /*if (celli == 0)
    {
        for (int cmpt=0; cmpt < nComps; ++cmpt)
        {
            result[cmpt] = 0;
        }
    }*/

    if (celli < size)
    {
        for (int cmpt=0; cmpt < nComps; ++cmpt)
            temp[celliLoc*nComps+cmpt] = fld[celli*nComps+cmpt];
        __syncthreads();

        if (celliLoc == 0)
        {
            double sum[nComps];
            for (int cmpt=0; cmpt < nComps; ++cmpt)
                sum[cmpt] = 0.0;
            for (int iThread = 0; iThread < NUM_THREADS_PER_BLOCK; ++iThread)
            {
                for (int cmpt=0; cmpt < nComps; ++cmpt)
                    sum[cmpt] += temp[iThread*nComps+cmpt];
            }
            for (int cmpt=0; cmpt < nComps; ++cmpt)
            {
                atomicAdd(&result[cmpt], sum[cmpt]);
            }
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
    __shared__ double temp[NUM_THREADS_PER_BLOCK*nComps];
    int celli    = blockIdx.x * blockDim.x + threadIdx.x;
    int celliLoc = threadIdx.x;
    temp[celliLoc] = 0.0;
    if (celli < size)
    {
        for (int cmpt=0; cmpt < nComps; ++cmpt)
            temp[celliLoc*nComps+cmpt] = fld[celli*nComps+cmpt];
        __syncthreads();
        if (celliLoc == 0)
        {
            double sum[nComps];
            for (int cmpt=0; cmpt < nComps; ++cmpt)
                sum[cmpt] = 0.0;
            for (int iThread = 0; iThread < NUM_THREADS_PER_BLOCK; ++iThread)
            {
                for (int cmpt=0; cmpt < nComps; ++cmpt)
                    sum[cmpt] += temp[iThread*nComps+cmpt];
            }
            for (int cmpt=0; cmpt < nComps; ++cmpt)
            {
                sum[cmpt] /= size;
                atomicAdd(&result[cmpt], sum[cmpt]);
            }
        }
    }
}

template<int nComps>
__global__
void cudaComputeReciprocal
(
    const int            size,
           double * const fld
)
{
    int i = blockIdx.x * blockDim.x + threadIdx.x;
    if (i < size*nComps)
    {
        fld[i] = 1.0 / (fld[i] + 1.e-20);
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
    int celli = blockIdx.x * blockDim.x + threadIdx.x;
    if (celli < size*nComps)
    {
        result[celli] += fld[celli];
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
    int celli = blockIdx.x * blockDim.x + threadIdx.x;
    if (celli < size*nComps)
    {
        result[celli] -= fld[celli];
    }
}

template<int nComps>
__global__
void cudaComputeUnaryProductField
(
    const int            size,
    const double * const fld,
          double * const result
)
{
    int celli = blockIdx.x * blockDim.x + threadIdx.x;
    if (celli < size)
    {
        for (int cmpt = 0; cmpt < nComps; ++cmpt)
        {
            result[cmpt + celli*nComps] *= fld[celli];
        }
    }
}

template<int nComps>
__global__
void cudaComputeUnaryDivisionField
(
    const int            size,
    const double * const fld,
          double * const result
)
{
    int celli = blockIdx.x * blockDim.x + threadIdx.x;
    if (celli < size)
    {
        for (int cmpt = 0; cmpt < nComps; ++cmpt)
        {
            result[cmpt + celli*nComps] /= fld[celli];
        }
    }

}

template<int nComps>
__global__
void cudaComputeOffset
(
    const int            size,
    const double * const offset,
          double * const result
)
{
    int celli = blockIdx.x * blockDim.x + threadIdx.x;
    if (celli < size)
    {
        for (int cmpt = 0; cmpt < nComps; ++cmpt)
        {
            result[cmpt + nComps*celli] += offset[cmpt];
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
    int celli = blockIdx.x * blockDim.x + threadIdx.x;
    if (celli < size*nComps)
    {
        result[celli] *= scalingFactor;
    }
}

template<int nComps>
__global__
void cudaLerp
(
    const int size,
    const double * const fldA,
    const double * const fldB,
    const double * const fldC,
    double * const fldD
)
{
    int celli = blockIdx.x * blockDim.x + threadIdx.x;
    if (celli<size)
    {
        for (int cmpt=0; cmpt<nComps; ++cmpt)
        {
            fldD[cmpt + nComps*celli] = (1.0 - fldC[celli])*fldA[cmpt + nComps*celli]
                                        + fldC[celli]*fldB[cmpt + nComps*celli];
        }
    }
}

__global__
void cudaNeg
(
    const int size,
    const double* fldAPtr,
    double* fldBPtr
)
{
    int celli = blockIdx.x * blockDim.x + threadIdx.x;
    if (celli<size)
    {
        fldBPtr[celli] = (fldAPtr[celli] < 0) ? 1.0 : 0.0;
    }
}

// * * * * * * * * * * * * Public Member Functions * * * * * * * * * * * * * //

template<typename Type>
void Foam::cudaFieldExecutor::negate(deviceField<Type>& fld) const
{
    const label nComps = pTraits<Type>::nComponents;
    const label numBlocks = (fld.size()*nComps + NUM_THREADS_PER_BLOCK - 1) / NUM_THREADS_PER_BLOCK;
    if (numBlocks <= 0)
        return;
    cudaNegate<nComps><<<numBlocks, NUM_THREADS_PER_BLOCK>>>
    (
        fld.size(),
        reinterpret_cast<double*>(fld.data())
    );
    CHECK_LAST_CUDA_ERROR();
    deviceSynchronize();
}

template<typename Type>
void Foam::cudaFieldExecutor::dot
(
    const deviceField<Type>& fld1,
    const deviceField<Type>& fld2,
    scalar& result
) const
{
    result = Zero;
    deviceField<scalar> tresult(1,Zero);
    const label nComps = pTraits<Type>::nComponents;
    const label numBlocks = (fld1.size()*nComps + NUM_THREADS_PER_BLOCK - 1) / NUM_THREADS_PER_BLOCK;
    if (numBlocks <= 0)
        return;
    cudaComputeDot<nComps><<<numBlocks, NUM_THREADS_PER_BLOCK>>>
    (
        fld1.size(),
        reinterpret_cast<const double*>(fld1.cdata()),
        reinterpret_cast<const double*>(fld2.cdata()),
        reinterpret_cast<double*>(tresult.data())
    );
    CHECK_LAST_CUDA_ERROR();
    deviceSynchronize();
    tresult.copyOut(&result);
}

template<typename Type>
void Foam::cudaFieldExecutor::axpy
(
    deviceField<Type>& fldy,
    const deviceField<Type>& fldx,
    const scalar alpha
) const
{
    const label nComps = pTraits<Type>::nComponents;
    const label numBlocks = (fldy.size()*nComps + NUM_THREADS_PER_BLOCK - 1) / NUM_THREADS_PER_BLOCK;
    if (numBlocks <= 0)
        return;
    cudaComputeAxpy<nComps><<<numBlocks, NUM_THREADS_PER_BLOCK>>>
    (
        fldy.size(),
        alpha,
        reinterpret_cast<const double*>(fldx.cdata()),
        reinterpret_cast<double*>(fldy.data())
    );
    CHECK_LAST_CUDA_ERROR();
    deviceSynchronize();
}

template<typename Type>
void Foam::cudaFieldExecutor::aypx
(
    deviceField<Type>& fldy,
    const deviceField<Type>& fldx,
    const scalar beta
) const
{
    const label nComps = pTraits<Type>::nComponents;
    const label numBlocks = (fldy.size()*nComps + NUM_THREADS_PER_BLOCK - 1) / NUM_THREADS_PER_BLOCK;
    if (numBlocks <= 0)
        return;
    cudaComputeAypx<nComps><<<numBlocks, NUM_THREADS_PER_BLOCK>>>
    (
        fldy.size(),
        beta,
        reinterpret_cast<const double*>(fldx.cdata()),
        reinterpret_cast<double*>(fldy.data())
    );
    CHECK_LAST_CUDA_ERROR();
    deviceSynchronize();
}

template<typename Type>
void Foam::cudaFieldExecutor::component
(
    const deviceField<Type>& fld,
    deviceField<typename Foam::deviceField<Type>::cmptType>& fldCmpt,
    const label direction
) const
{
    const label nComps = pTraits<Type>::nComponents;
    const label numBlocks = (fld.size() + NUM_THREADS_PER_BLOCK - 1) / NUM_THREADS_PER_BLOCK;
    if (numBlocks <= 0)
        return;
    cudaExtractComponent<nComps><<<numBlocks, NUM_THREADS_PER_BLOCK>>>
    (
        direction,
        fld.size(),
        reinterpret_cast<const double*>(fld.cdata()),
        reinterpret_cast<double*>(fldCmpt.data())
    );
    CHECK_LAST_CUDA_ERROR();
    deviceSynchronize();
}

template<typename Type>
void Foam::cudaFieldExecutor::replace
(
    deviceField<Type>& fld,
    const deviceField<typename Foam::deviceField<Type>::cmptType>& fldCmpt,
    const label direction
) const
{
    const label nComps = pTraits<Type>::nComponents;
    const label numBlocks = (fld.size() + NUM_THREADS_PER_BLOCK - 1) / NUM_THREADS_PER_BLOCK;
    if (numBlocks <= 0)
        return;
    cudaReplaceComponent<nComps><<<numBlocks, NUM_THREADS_PER_BLOCK>>>
    (
        direction,
        fld.size(),
        reinterpret_cast<const double*>(fldCmpt.cdata()),
        reinterpret_cast<double*>(fld.data())
    );
    CHECK_LAST_CUDA_ERROR();
    deviceSynchronize();
}

template<typename Type>
void Foam::cudaFieldExecutor::replace
(
    deviceField<Type>& fld,
    const label direction,
    const scalar value
) const
{
    const label nComps = pTraits<Type>::nComponents;
    const label numBlocks = (fld.size() + NUM_THREADS_PER_BLOCK - 1) / NUM_THREADS_PER_BLOCK;
    if (numBlocks <= 0)
        return;
    cudaReplaceComponent<nComps><<<numBlocks, NUM_THREADS_PER_BLOCK>>>
    (
        direction,
        fld.size(),
        value,
        reinterpret_cast<double*>(fld.data())
    );
    CHECK_LAST_CUDA_ERROR();
    deviceSynchronize();
}

template<typename Type>
void Foam::cudaFieldExecutor::normL1
(
    const deviceField<Type>& fld,
    scalar& result
) const
{
    result = Zero;
    deviceField<scalar> tresult(1,Zero);
    const label nComps = pTraits<Type>::nComponents;
    const label numBlocks = (fld.size()*nComps + NUM_THREADS_PER_BLOCK - 1) / NUM_THREADS_PER_BLOCK;
    if (numBlocks <= 0)
        return;
    cudaComputeNormL1<nComps><<<numBlocks, NUM_THREADS_PER_BLOCK>>>
    (
        fld.size(),
        reinterpret_cast<const double*>(fld.cdata()),
        reinterpret_cast<double*>(tresult.data())
    );
    CHECK_LAST_CUDA_ERROR();
    deviceSynchronize();
    tresult.copyOut(&result);
}

template<typename Type>
void Foam::cudaFieldExecutor::average
(
    const deviceField<Type>& fld,
    Type& result
) const
{
    result = Zero;
    deviceField<Type> tresult(1,Zero);
    const label nComps = pTraits<Type>::nComponents;
    const label numBlocks = (fld.size() + NUM_THREADS_PER_BLOCK - 1) / NUM_THREADS_PER_BLOCK;
    if (numBlocks <= 0)
        return;
    cudaComputeAverage<nComps><<<numBlocks, NUM_THREADS_PER_BLOCK>>>
    (
        fld.size(),
        reinterpret_cast<const double*>(fld.cdata()),
        reinterpret_cast<double*>(tresult.data())
    );
    CHECK_LAST_CUDA_ERROR();
    deviceSynchronize();
    tresult.copyOut(&result);
}

template<typename Type>
void Foam::cudaFieldExecutor::sum
(
    const deviceField<Type>& fld,
    Type& result
) const
{
    result = Zero;
    deviceField<Type> tresult(1,Zero);
    const label nComps = pTraits<Type>::nComponents;
    const label numBlocks = (fld.size() + NUM_THREADS_PER_BLOCK - 1) / NUM_THREADS_PER_BLOCK;
    if (numBlocks <= 0)
        return;
    cudaComputeSum<nComps><<<numBlocks, NUM_THREADS_PER_BLOCK>>>
    (
        fld.size(),
        reinterpret_cast<const double*>(fld.cdata()),
        reinterpret_cast<double*>(tresult.data())
    );
    CHECK_LAST_CUDA_ERROR();
    deviceSynchronize();
    tresult.copyOut(&result);
}

template<typename Type>
void Foam::cudaFieldExecutor::reciprocal
(
    deviceField<Type>& fld
) const
{
    const label nComps = pTraits<Type>::nComponents;
    const label numBlocks = (fld.size()*nComps + NUM_THREADS_PER_BLOCK - 1) / NUM_THREADS_PER_BLOCK;
    if (numBlocks <= 0)
        return;
    cudaComputeReciprocal<nComps><<<numBlocks, NUM_THREADS_PER_BLOCK>>>
    (
        fld.size(),
        reinterpret_cast<scalar*>(fld.data())
    );
    CHECK_LAST_CUDA_ERROR();
    deviceSynchronize();
}

template<typename Type>
void Foam::cudaFieldExecutor::add
(
    deviceField<Type>& fld1,
    const deviceField<Type>& fld2
) const
{
    const label nComps = pTraits<Type>::nComponents;
    const label numBlocks = (fld1.size()*nComps + NUM_THREADS_PER_BLOCK - 1) / NUM_THREADS_PER_BLOCK;
    if (numBlocks <= 0)
        return;
    cudaComputeUnarySumField<nComps><<<numBlocks, NUM_THREADS_PER_BLOCK>>>
    (
        fld1.size(),
        reinterpret_cast<const double*>(fld2.cdata()),
        reinterpret_cast<double*>(fld1.data())
    );
    CHECK_LAST_CUDA_ERROR();
    deviceSynchronize();
}

template<typename Type>
void Foam::cudaFieldExecutor::subtract
(
    deviceField<Type>& fld1,
    const deviceField<Type>& fld2
) const
{
    const label nComps = pTraits<Type>::nComponents;
    const label numBlocks = (fld1.size()*nComps + NUM_THREADS_PER_BLOCK - 1) / NUM_THREADS_PER_BLOCK;
    if (numBlocks <= 0)
        return;
    cudaComputeUnarySubtractionField<nComps><<<numBlocks, NUM_THREADS_PER_BLOCK>>>
    (
        fld1.size(),
        reinterpret_cast<const double*>(fld2.cdata()),
        reinterpret_cast<double*>(fld1.data())
    );
    CHECK_LAST_CUDA_ERROR();
    deviceSynchronize();
}

template<typename Type>
void Foam::cudaFieldExecutor::mul
(
    deviceField<Type>& fld1,
    const deviceField<scalar>& fld2
) const
{
    const label nComps = pTraits<Type>::nComponents;
    const label numBlocks = (fld1.size() + NUM_THREADS_PER_BLOCK - 1) / NUM_THREADS_PER_BLOCK;
    if (numBlocks <= 0)
        return;
    cudaComputeUnaryProductField<nComps><<<numBlocks, NUM_THREADS_PER_BLOCK>>>
    (
        fld1.size(),
        reinterpret_cast<const double*>(fld2.cdata()),
        reinterpret_cast<double*>(fld1.data())
    );
    CHECK_LAST_CUDA_ERROR();
    deviceSynchronize();
}

template<typename Type>
void Foam::cudaFieldExecutor::divide
(
    deviceField<Type>& fld1,
    const deviceField<scalar>& fld2
) const
{
    const label nComps = pTraits<Type>::nComponents;
    const label numBlocks = (fld1.size() + NUM_THREADS_PER_BLOCK - 1) / NUM_THREADS_PER_BLOCK;
    if (numBlocks <= 0)
        return;
    cudaComputeUnaryDivisionField<nComps><<<numBlocks, NUM_THREADS_PER_BLOCK>>>
    (
        fld1.size(),
        reinterpret_cast<const double*>(fld2.cdata()),
        reinterpret_cast<double*>(fld1.data())
    );
    CHECK_LAST_CUDA_ERROR();
    deviceSynchronize();
}

template<typename Type>
void Foam::cudaFieldExecutor::add
(
    deviceField<Type>& fld,
    const Type& value
) const
{
    const label nComps = pTraits<Type>::nComponents;
    const label numBlocks = (fld.size() + NUM_THREADS_PER_BLOCK - 1) / NUM_THREADS_PER_BLOCK;
    if (numBlocks <= 0)
        return;
    cudaComputeOffset<nComps><<<numBlocks, NUM_THREADS_PER_BLOCK>>>
    (
        fld.size(),
        reinterpret_cast<const double*>(&value),
        reinterpret_cast<double*>(fld.data())
    );
    CHECK_LAST_CUDA_ERROR();
    deviceSynchronize();
}

template<typename Type>
void Foam::cudaFieldExecutor::scale
(
    deviceField<Type>& fld,
    const scalar& value
) const
{
    const label nComps = pTraits<Type>::nComponents;
    const label numBlocks = (fld.size()*nComps + NUM_THREADS_PER_BLOCK - 1) / NUM_THREADS_PER_BLOCK;
    if (numBlocks <= 0)
        return;
    cudacomputeScaling<nComps><<<numBlocks, NUM_THREADS_PER_BLOCK>>>
    (
        fld.size(),
        static_cast<double>(value),
        reinterpret_cast<double*>(fld.data())
    );
    CHECK_LAST_CUDA_ERROR();
    deviceSynchronize();
}


template<typename Type>
void Foam::cudaFieldExecutor::lerp
(
    const deviceField<Type>& fldA,
    const deviceField<Type>& fldB,
    const deviceField<scalar>& fldC,
    deviceField<Type>& fldD
) const
{
    if (fldA.size()) // This check is made since the function can be called for patches
    {
        const label nComps = pTraits<Type>::nComponents;
        const label numBlocks = (fldA.size() + NUM_THREADS_PER_BLOCK - 1) / NUM_THREADS_PER_BLOCK;
        cudaLerp<nComps><<<numBlocks, NUM_THREADS_PER_BLOCK>>>
        (
            fldA.size(),
            reinterpret_cast<const double *>(fldA.cdata()),
            reinterpret_cast<const double *>(fldB.cdata()),
            fldC.cdata(),
            reinterpret_cast<double *>(fldD.data())
        );
        CHECK_LAST_CUDA_ERROR();
        deviceSynchronize();
    }
    return;
}

void Foam::cudaFieldExecutor::neg
(
    const deviceField<scalar>& fldA,
    deviceField<scalar>& fldB
) const
{
    const label numBlocks = (fldA.size() + NUM_THREADS_PER_BLOCK - 1) / NUM_THREADS_PER_BLOCK;
    const scalar* fldAPtr = fldA.cdata();
    scalar* fldBPtr = fldB.data();
    if (fldA.size()) // This check is made since the function can be called for patches
    {
        cudaNeg<<<numBlocks, NUM_THREADS_PER_BLOCK>>>
        (
            fldA.size(),
            fldAPtr,
            fldBPtr
        );
    }
    return;
}

// * * * * * * * * * * * * * Explicit instantiations  * * * * * * * * * * * //

#define makecudaFieldExecutorFunctions(Type)                                                                                     \
template void Foam::cudaFieldExecutor::negate(Foam::deviceField<Type>&) const;                                                   \
template void Foam::cudaFieldExecutor::dot(const Foam::deviceField<Type>&, const Foam::deviceField<Type>&, Foam::scalar&) const; \
template void Foam::cudaFieldExecutor::axpy(Foam::deviceField<Type>&, const Foam::deviceField<Type>&, const Foam::scalar) const; \
template void Foam::cudaFieldExecutor::aypx(Foam::deviceField<Type>&, const Foam::deviceField<Type>&, const Foam::scalar) const; \
template void Foam::cudaFieldExecutor::component(const Foam::deviceField<Type>&, Foam::deviceField<typename Foam::deviceField<Type>::cmptType> &, const Foam::label) const; \
template void Foam::cudaFieldExecutor::replace(Foam::deviceField<Type>&, const Foam::deviceField<typename Foam::deviceField<Type>::cmptType>&, const Foam::label) const;    \
template void Foam::cudaFieldExecutor::replace(Foam::deviceField<Type>&, const Foam::label, const Foam::scalar) const; \
template void Foam::cudaFieldExecutor::normL1(const Foam::deviceField<Type>&, Foam::scalar&) const;                    \
template void Foam::cudaFieldExecutor::average(const Foam::deviceField<Type>&, Type&) const;                           \
template void Foam::cudaFieldExecutor::sum(const Foam::deviceField<Type>&, Type&) const;                               \
template void Foam::cudaFieldExecutor::reciprocal(Foam::deviceField<Type>&) const;                                     \
template void Foam::cudaFieldExecutor::add(Foam::deviceField<Type>&, const Foam::deviceField<Type>&) const;            \
template void Foam::cudaFieldExecutor::subtract(Foam::deviceField<Type>&, const Foam::deviceField<Type>&) const;       \
template void Foam::cudaFieldExecutor::mul(Foam::deviceField<Type>&, const Foam::deviceField<scalar>&) const;          \
template void Foam::cudaFieldExecutor::divide(Foam::deviceField<Type>&, const Foam::deviceField<scalar>&) const;       \
template void Foam::cudaFieldExecutor::add(Foam::deviceField<Type>&, const Type&) const;                               \
template void Foam::cudaFieldExecutor::scale(Foam::deviceField<Type>&, const scalar&) const;                           \
template void Foam::cudaFieldExecutor::lerp(const Foam::deviceField<Type>&, const Foam::deviceField<Type>&,            \
                                            const Foam::deviceField<scalar>&, deviceField<Type>& fldD) const;

makecudaFieldExecutorFunctions(Foam::scalar)
makecudaFieldExecutorFunctions(Foam::vector)
makecudaFieldExecutorFunctions(Foam::tensor)


// ************************************************************************* //


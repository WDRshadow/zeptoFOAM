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

#include <cmath>
#include <cub/cub.cuh>

#include "zero.H"
#include "vector.H"
#include "cudaError.H"
#include "reduction.H"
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
    const int idx = blockIdx.x * blockDim.x + threadIdx.x;
    const int stride = gridDim.x * blockDim.x;
    for(int i = idx; i < size*nComps; i += stride)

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
    const int blockSize = NUM_THREADS_PER_BLOCK;
    __shared__ double sdata[NUM_THREADS_PER_BLOCK];
    const int idx = 2 * blockIdx.x * blockDim.x + threadIdx.x;
    const int stride = 2 * gridDim.x * blockDim.x;
    const int tid = threadIdx.x;
    const int gsize = size*nComps;
    sdata[tid] = 0.0;
    for (int id = idx; id < gsize; id += stride)
    {
        const int idplusoffset = id + blockDim.x;
        if (idplusoffset < gsize)
        {
            sdata[tid] = fldX[id]*fldY[id] + fldX[idplusoffset]*fldY[idplusoffset];
        }
        else
        {
            sdata[tid] = fldX[id]*fldY[id];
        }

        __syncthreads();

        if (blockSize >= 512) { if (tid < 256) { sdata[tid] += sdata[tid + 256]; } __syncthreads(); }
        if (blockSize >= 256) { if (tid < 128) { sdata[tid] += sdata[tid + 128]; } __syncthreads(); }
        if (blockSize >= 128) { if (tid < 64)  { sdata[tid] += sdata[tid + 64];  } __syncthreads(); }

        if (tid < 32)
        {
            warpReduce<blockSize>(sdata, tid);
        }

        if (tid == 0)
        {
            atomicAdd(result, sdata[0]);
        }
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
    const int idx = blockIdx.x * blockDim.x + threadIdx.x;
    const int stride = gridDim.x * blockDim.x;
    for(int celli    = idx; celli    < size; celli    += stride)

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
    const int idx = blockIdx.x * blockDim.x + threadIdx.x;
    const int stride = gridDim.x * blockDim.x;
    for(int celli    = idx; celli    < size; celli    += stride)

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
    const int idx = blockIdx.x * blockDim.x + threadIdx.x;
    const int stride = gridDim.x * blockDim.x;
    for(int celli    = idx; celli    < size; celli    += stride)
    {
        dest[nComps*celli + direction] = value;
    }
}

template<int nCompsFld, int nCompsRes>
__global__
void cudaMagExecutor
(
    const int size,
    const double * const fldPtr,
    double * const resPtr
)
{
    const int idx = blockIdx.x * blockDim.x + threadIdx.x;
    const int stride = gridDim.x * blockDim.x;
    const int nCompsRatio = nCompsFld / nCompsRes;
    for(int celli = idx; celli < size; celli += stride)
    {
        for(int cmptRes = 0; cmptRes < nCompsRes; ++cmptRes)
        {
            double tmp = 0.0;
            for(int cmptFld = cmptRes*nCompsRatio; cmptFld < (cmptRes+1)*nCompsRatio; ++cmptFld)
            {
                tmp += fldPtr[nCompsFld*celli + cmptFld]*fldPtr[nCompsFld*celli + cmptFld];
            }
            resPtr[nCompsRes*celli + cmptRes] = sqrt(tmp);
        }
    }
}

template<int nComps>
__global__
void cudaCmptMultiplyExecutorExecutor
(
    const int size,
    const double * const fld1Ptr,
    const double * const fld2Ptr,
    double * const resPtr
)
{
    const int idx = blockIdx.x * blockDim.x + threadIdx.x;
    const int stride = gridDim.x * blockDim.x;
    for(int celli = idx; celli < size; celli += stride)
    {
        for(int cmpt = 0; cmpt < nComps; ++cmpt)
        {
            resPtr[nComps*celli + cmpt] = fld1Ptr[nComps*celli + cmpt]*fld2Ptr[nComps*celli + cmpt];
        }
    }
}

template<int nComps>
__global__
void cudaComputesumMag
(
    const int            size,
    const double * const fld,
          double * const result
)
{
    const int blockSize = NUM_THREADS_PER_BLOCK;
    __shared__ double sdata[NUM_THREADS_PER_BLOCK];
    const int idx = 2 * blockIdx.x * blockDim.x + threadIdx.x;
    const int stride = 2 * gridDim.x * blockDim.x;
    const int tid = threadIdx.x;
    const int gsize = size;
    sdata[tid] = 0.0;

    for (int id = idx; id < gsize; id += stride)
    {
        const int idplusoffset = id + blockDim.x;
        if (idplusoffset < gsize)
        {
            double localSumMag1 = 0.;
            double localSumMag2 = 0.;
            for (int iComp=0; iComp<nComps; ++iComp)
            {
                localSumMag1 += fld[nComps*id + iComp]*fld[nComps*id + iComp];
                localSumMag2 += fld[nComps*idplusoffset + iComp]*fld[nComps*idplusoffset + iComp];
            }
            localSumMag1 = sqrt(localSumMag1);
            localSumMag2 = sqrt(localSumMag2);

            sdata[tid] = localSumMag1 + localSumMag2;
        }
        else
        {
            double localSumMag = 0.;
            for (int iComp=0; iComp<nComps; ++iComp)
            {
                localSumMag += fld[nComps*id + iComp]*fld[nComps*id + iComp];
            }
            localSumMag = sqrt(localSumMag);
            sdata[tid] = localSumMag;
        }

        __syncthreads();

        if (blockSize >= 512) { if (tid < 256) { sdata[tid] += sdata[tid + 256]; } __syncthreads(); }
        if (blockSize >= 256) { if (tid < 128) { sdata[tid] += sdata[tid + 128]; } __syncthreads(); }
        if (blockSize >= 128) { if (tid < 64)  { sdata[tid] += sdata[tid + 64];  } __syncthreads(); }

        if (tid < 32)
        {
            warpReduce<blockSize>(sdata, tid);
        }

        if (tid == 0)
        {
            atomicAdd(result, sdata[0]);
        }
    }
}

template<int nComps>
__global__
void cudaComputeSum
(
    const int            cmpt,
    const int            size,
    const double * const fld,
          double * const result
)
{
    const int blockSize = NUM_THREADS_PER_BLOCK;
    __shared__ double sdata[NUM_THREADS_PER_BLOCK];
    const int idx = 2 * blockIdx.x * blockDim.x + threadIdx.x;
    const int stride = 2 * gridDim.x * blockDim.x;
    const int tid = threadIdx.x;
    const int gsize = size;
    sdata[tid] = 0.0;
    for (int id = idx; id < gsize; id += stride)
    {
        const int idplusoffset = id + blockDim.x;
        if (idplusoffset < size)
        {
            sdata[tid] = fld[cmpt + id*nComps] + fld[cmpt + idplusoffset*nComps];
        }
        else
        {
            sdata[tid] = fld[cmpt + id*nComps];
        }

        __syncthreads();

        if (blockSize >= 512) { if (tid < 256) { sdata[tid] += sdata[tid + 256]; } __syncthreads(); }
        if (blockSize >= 256) { if (tid < 128) { sdata[tid] += sdata[tid + 128]; } __syncthreads(); }
        if (blockSize >= 128) { if (tid < 64)  { sdata[tid] += sdata[tid + 64];  } __syncthreads(); }

        if (tid < 32)
        {
            warpReduce<blockSize>(sdata, tid);
        }

        if (tid == 0)
        {
            atomicAdd(&result[cmpt], sdata[0]);
        }
    }
}

//template<int nComps>
__global__
void cudaComputeMinScalar
(
    //const int            cmpt,
    const int            size,
    const double * const fld,
          double * result
)
{
    const int blockSize = NUM_THREADS_PER_BLOCK;
    __shared__ double sdata[NUM_THREADS_PER_BLOCK];
    const int idx = 2 * blockIdx.x * blockDim.x + threadIdx.x;
    const int stride = 2 * gridDim.x * blockDim.x;
    const int tid = threadIdx.x;
    const int gsize = size;
    sdata[tid] = *result;
    double tmp;
    for (int id = idx; id < gsize; id += stride)
    {
        const int idplusoffset = id + blockDim.x;
        if (idplusoffset < size)
        {
            tmp = min(fld[id],fld[idplusoffset]);
        }
        else
        {
            tmp = fld[id];
        }
        sdata[tid] = min(tmp,sdata[tid]);
    }

    __syncthreads();

        if (blockSize >= 512) { if (tid < 256) { sdata[tid] = min(sdata[tid],sdata[tid + 256]); } __syncthreads(); }
        if (blockSize >= 256) { if (tid < 128) { sdata[tid] = min(sdata[tid],sdata[tid + 128]); } __syncthreads(); }
        if (blockSize >= 128) { if (tid < 64)  { sdata[tid] = min(sdata[tid],sdata[tid + 64]);  } __syncthreads(); }

        if (tid < 32)
        {
            warpReduceMin<blockSize>(sdata, tid);
        }

        if (tid == 0)
        {
            atomicMin((long long int*)result,__double_as_longlong(sdata[0]));
        }
}

__global__
void cudaComputeMaxScalar
(
    //const int            cmpt,
    const int            size,
    const double * const fld,
          double * result
)
{
    const int blockSize = NUM_THREADS_PER_BLOCK;
    __shared__ double sdata[NUM_THREADS_PER_BLOCK];
    const int idx = 2 * blockIdx.x * blockDim.x + threadIdx.x;
    const int stride = 2 * gridDim.x * blockDim.x;
    const int tid = threadIdx.x;
    const int gsize = size;
    sdata[tid] = *result;
    double tmp;
    for (int id = idx; id < gsize; id += stride)
    {
        const int idplusoffset = id + blockDim.x;
        if (idplusoffset < size)
        {
            tmp = max(fld[id],fld[idplusoffset]);
        }
        else
        {
            tmp = fld[id];
        }
        sdata[tid] = max(tmp,sdata[tid]);
    }

    __syncthreads();

        if (blockSize >= 512) { if (tid < 256) { sdata[tid] = max(sdata[tid],sdata[tid + 256]); } __syncthreads(); }
        if (blockSize >= 256) { if (tid < 128) { sdata[tid] = max(sdata[tid],sdata[tid + 128]); } __syncthreads(); }
        if (blockSize >= 128) { if (tid < 64)  { sdata[tid] = max(sdata[tid],sdata[tid + 64]);  } __syncthreads(); }

        if (tid < 32)
        {
            warpReduceMax<blockSize>(sdata, tid);
        }

        if (tid == 0)
        {
            atomicMax((long long int*)result,__double_as_longlong(sdata[0]));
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
    const int idx = blockIdx.x * blockDim.x + threadIdx.x;
    const int stride = gridDim.x * blockDim.x;
    for(int i = idx; i < size*nComps; i += stride)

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
    const int idx = blockIdx.x * blockDim.x + threadIdx.x;
    const int stride = gridDim.x * blockDim.x;
    for(int celli = idx; celli < size*nComps; celli += stride)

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
    const int idx = blockIdx.x * blockDim.x + threadIdx.x;
    const int stride = gridDim.x * blockDim.x;
    for(int celli = idx; celli < size*nComps; celli += stride)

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
    const int idx = blockIdx.x * blockDim.x + threadIdx.x;
    const int stride = gridDim.x * blockDim.x;
    for(int celli = idx; celli < size; celli += stride)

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
    const int idx = blockIdx.x * blockDim.x + threadIdx.x;
    const int stride = gridDim.x * blockDim.x;
    for(int celli = idx; celli < size; celli += stride)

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
    const int idx = blockIdx.x * blockDim.x + threadIdx.x;
    const int stride = gridDim.x * blockDim.x;
    for(int celli = idx; celli < size; celli += stride)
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
    const int idx = blockIdx.x * blockDim.x + threadIdx.x;
    const int stride = gridDim.x * blockDim.x;
    for(int celli = idx; celli < size*nComps; celli += stride)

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
    const int idx = blockIdx.x * blockDim.x + threadIdx.x;
    const int stride = gridDim.x * blockDim.x;
    for(int celli = idx; celli < size; celli += stride)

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
    const int idx = blockIdx.x * blockDim.x + threadIdx.x;
    const int stride = gridDim.x * blockDim.x;
    for(int celli = idx; celli < size; celli += stride)

    {
        fldBPtr[celli] = (fldAPtr[celli] < 0) ? 1.0 : 0.0;
    }
}

__global__
void cudaMin
(
    const int size,
    const double val,
    const double* fldAPtr,
    double* fldBPtr
)
{
    const int idx = blockIdx.x * blockDim.x + threadIdx.x;
    const int stride = gridDim.x * blockDim.x;
    for(int celli = idx; celli < size; celli += stride)
    {
        fldBPtr[celli] = min(fldAPtr[celli], val);
    }
}

__global__
void cudaMax
(
    const int size,
    const double val,
    const double* fldAPtr,
    double* fldBPtr
)
{
    const int idx = blockIdx.x * blockDim.x + threadIdx.x;
    const int stride = gridDim.x * blockDim.x;

    for(int celli = idx; celli < size; celli += stride)
    {
        fldBPtr[celli] = max(fldAPtr[celli], val);
    }
}

__global__
void cudaMaxField
(
    const int size,
    const double* fldAPtr,
    const double* fldBPtr,
    double* fldCPtr
)
{
    const int idx = blockIdx.x * blockDim.x + threadIdx.x;
    const int stride = gridDim.x * blockDim.x;

    for(int celli = idx; celli < size; celli += stride)
    {
        fldCPtr[celli] = max(fldAPtr[celli], fldBPtr[celli]);
    }
}

__global__
void cudaMinField
(
    const int size,
    const double* fldAPtr,
    const double* fldBPtr,
    double* fldCPtr
)
{
    const int idx = blockIdx.x * blockDim.x + threadIdx.x;
    const int stride = gridDim.x * blockDim.x;

    for(int celli = idx; celli < size; celli += stride)
    {
        fldCPtr[celli] = min(fldAPtr[celli], fldBPtr[celli]);
    }
}

__global__
void cudaPos0
(
    const int size,
    const double* fldAPtr,
    double* fldBPtr
)
{
    const int idx = blockIdx.x * blockDim.x + threadIdx.x;
    const int stride = gridDim.x * blockDim.x;
    for(int celli = idx; celli < size; celli += stride)

    {
        fldBPtr[celli] = (fldAPtr[celli] >= 0) ? 1 : 0;
    }
}

__global__
void cudaPos
(
    const int size,
    const double* fldAPtr,
    double* fldBPtr
)
{
    const int idx = blockIdx.x * blockDim.x + threadIdx.x;
    const int stride = gridDim.x * blockDim.x;
    for(int celli = idx; celli < size; celli += stride)

    {
        fldBPtr[celli] = (fldAPtr[celli] > 0) ? 1 : 0;
    }
}

__global__
void cudaSqrt
(
    const int size,
    const double* fldAPtr,
    double* fldBPtr
)
{
    const int idx = blockIdx.x * blockDim.x + threadIdx.x;
    const int stride = gridDim.x * blockDim.x;
    for(int celli = idx; celli < size; celli += stride)

    {
        fldBPtr[celli] = sqrt(fldAPtr[celli]);
    }
}

__global__
void cudaComputeInnerProdVec
(
    const int            size,
    const double * const fld1,
    const double * const fld2,
          double * const result
)
{
    const int idx = blockIdx.x * blockDim.x + threadIdx.x;
    const int stride = gridDim.x * blockDim.x;

    for(int celli = idx; celli < size; celli += stride)
    {
        result[celli] = fld1[0 + celli*3]*fld2[0 + celli*3] +
                        fld1[1 + celli*3]*fld2[1 + celli*3] +
                        fld1[2 + celli*3]*fld2[2 + celli*3] ;
    }
}

template<int nComps>
__global__
void cudaSqrExecutor
(
    const int size,
    const double * const fldPtr,
    double * const resPtr
)
{
    const int nCompsRes = nComps*nComps;
    const int idx = blockIdx.x * blockDim.x + threadIdx.x;
    const int stride = gridDim.x * blockDim.x;
    for(int celli = idx; celli < size; celli += stride)
    {
        for(int cmptFld1 = 0; cmptFld1 < nComps; ++cmptFld1)
        {
            for(int cmptFld2 = 0; cmptFld2 < nComps; ++cmptFld2)
            {
                const int cmptRes = nComps*cmptFld1 + cmptFld2;
                resPtr[nCompsRes*celli + cmptRes] = fldPtr[nComps*celli + cmptFld1]*fldPtr[nComps*celli + cmptFld2];
            }
        }
    }
}

__global__
void cudaConstDividedByField
(
    const int size,
    const double s,
    double * const fld
)
{
    const int idx = blockIdx.x * blockDim.x + threadIdx.x;
    const int stride = gridDim.x * blockDim.x;
    for(int celli = idx; celli < size; celli += stride)
    {
        fld[celli] = s/fld[celli];
    }
    return;
}

// * * * * * * * * * * * * Public Member Functions * * * * * * * * * * * * * //

template<typename Type>
void Foam::cudaFieldExecutor::negate(deviceField<Type>& fld) const
{
    const label nComps = pTraits<Type>::nComponents;
    const int numBlocks = SET_NUM_BLOCKS(fld.size()*nComps);
    if (numBlocks <= 0)
        return;
    cudaNegate<nComps><<<numBlocks, NUM_THREADS_PER_BLOCK>>>
    (
        fld.size(),
        reinterpret_cast<double*>(fld.data())
    );
    CHECK_LAST_CUDA_ERROR();
}

template<typename Type>
void Foam::cudaFieldExecutor::sumProd
(
    const deviceField<Type>& fld1,
    const deviceField<Type>& fld2,
    scalar& result
) const
{
    result = Zero;
    deviceField<scalar> tresult(1, Zero);
    const label nComps = pTraits<Type>::nComponents;
    const label numBlocks = SET_NUM_BLOCKS_MULTI(fld1.size()*nComps, 2);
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
    tresult.copyOut(&result);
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
    const int numBlocks = SET_NUM_BLOCKS(fld.size());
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
    const int numBlocks = SET_NUM_BLOCKS(fld.size());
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
    const int numBlocks = SET_NUM_BLOCKS(fld.size());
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
}

template<typename Type>
void Foam::cudaFieldExecutor::magExecutor
(
    const deviceField<Type>& fld,
    deviceField<typename typeOfMag<Type>::type>& res
) const
{
    const label nCompsFld = pTraits<Type>::nComponents;
    const label nCompsRes = pTraits<typename typeOfMag<Type>::type>::nComponents;
    const int numBlocks = SET_NUM_BLOCKS(fld.size());
    if (numBlocks <= 0)
        return;
    cudaMagExecutor<nCompsFld, nCompsRes><<<numBlocks, NUM_THREADS_PER_BLOCK>>>
    (
        fld.size(),
        reinterpret_cast<const double*>(fld.cdata()),
        reinterpret_cast<double*>(res.data())
    );
    CHECK_LAST_CUDA_ERROR();
}

template<typename Type>
void Foam::cudaFieldExecutor::cmptMultiplyExecutor
(
    const deviceField<Type>& fld1,
    const deviceField<Type>& fld2,
    deviceField<Type>& res
) const
{
    const label nComps = pTraits<Type>::nComponents;
    const int numBlocks = SET_NUM_BLOCKS(fld1.size());
    if (numBlocks <= 0)
        return;
    cudaCmptMultiplyExecutorExecutor<nComps><<<numBlocks, NUM_THREADS_PER_BLOCK>>>
    (
        fld1.size(),
        reinterpret_cast<const double*>(fld1.cdata()),
        reinterpret_cast<const double*>(fld2.cdata()),
        reinterpret_cast<double*>(res.data())
    );
    CHECK_LAST_CUDA_ERROR();
}

template<typename Type>
void Foam::cudaFieldExecutor::sumMag
(
    const deviceField<Type>& fld,
    scalar& result
) const
{
    result = Zero;
    deviceField<scalar> tresult(1, Zero);
    const label nComps = pTraits<Type>::nComponents;
    const label numBlocks = SET_NUM_BLOCKS_MULTI(fld.size(), 2);
    if (numBlocks <= 0)
        return;
    cudaComputesumMag<nComps><<<numBlocks, NUM_THREADS_PER_BLOCK>>>
    (
        fld.size(),
        reinterpret_cast<const double*>(fld.cdata()),
        reinterpret_cast<double*>(tresult.data())
    );
    CHECK_LAST_CUDA_ERROR();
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
    deviceField<Type> tresult(1, Zero);
    const label nComps = pTraits<Type>::nComponents;
    const label numBlocks = SET_NUM_BLOCKS_MULTI(fld.size(), 2);
    if (numBlocks <= 0)
        return;
    for (label cmpt=0; cmpt<nComps; ++cmpt)
    {
        cudaComputeSum<nComps><<<numBlocks, NUM_THREADS_PER_BLOCK>>>
        (
            cmpt,
            fld.size(),
            reinterpret_cast<const double*>(fld.cdata()),
            reinterpret_cast<double*>(tresult.data())
        );
        CHECK_LAST_CUDA_ERROR();
    }
    tresult.copyOut(&result);
    result /= fld.size();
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
    const label numBlocks = (fld.size() + 2*NUM_THREADS_PER_BLOCK - 1) / (2*NUM_THREADS_PER_BLOCK);
    if (numBlocks <= 0)
        return;
    for (label cmpt=0; cmpt<nComps; ++cmpt)
    {
        cudaComputeSum<nComps><<<numBlocks, NUM_THREADS_PER_BLOCK>>>
        (
            cmpt,
            fld.size(),
            reinterpret_cast<const double*>(fld.cdata()),
            reinterpret_cast<double*>(tresult.data())
        );
        CHECK_LAST_CUDA_ERROR();
    }
    tresult.copyOut(&result);
}

template<typename Type>
void Foam::cudaFieldExecutor::reciprocal
(
    deviceField<Type>& fld
) const
{
    const label nComps = pTraits<Type>::nComponents;
    const int numBlocks = SET_NUM_BLOCKS(fld.size()*nComps);
    if (numBlocks <= 0)
        return;
    cudaComputeReciprocal<nComps><<<numBlocks, NUM_THREADS_PER_BLOCK>>>
    (
        fld.size(),
        reinterpret_cast<scalar*>(fld.data())
    );
    CHECK_LAST_CUDA_ERROR();
}

template<typename Type>
void Foam::cudaFieldExecutor::add
(
    deviceField<Type>& fld1,
    const deviceField<Type>& fld2
) const
{
    const label nComps = pTraits<Type>::nComponents;
    const int numBlocks = SET_NUM_BLOCKS(fld1.size()*nComps);
    if (numBlocks <= 0)
        return;
    cudaComputeUnarySumField<nComps><<<numBlocks, NUM_THREADS_PER_BLOCK>>>
    (
        fld1.size(),
        reinterpret_cast<const double*>(fld2.cdata()),
        reinterpret_cast<double*>(fld1.data())
    );
    CHECK_LAST_CUDA_ERROR();
}

template<typename Type>
void Foam::cudaFieldExecutor::subtract
(
    deviceField<Type>& fld1,
    const deviceField<Type>& fld2
) const
{
    const label nComps = pTraits<Type>::nComponents;
    const int numBlocks = SET_NUM_BLOCKS(fld1.size()*nComps);
    if (numBlocks <= 0)
        return;
    cudaComputeUnarySubtractionField<nComps><<<numBlocks, NUM_THREADS_PER_BLOCK>>>
    (
        fld1.size(),
        reinterpret_cast<const double*>(fld2.cdata()),
        reinterpret_cast<double*>(fld1.data())
    );
    CHECK_LAST_CUDA_ERROR();
}

template<typename Type>
void Foam::cudaFieldExecutor::mul
(
    deviceField<Type>& fld1,
    const deviceField<scalar>& fld2
) const
{
    const label nComps = pTraits<Type>::nComponents;
    const int numBlocks = SET_NUM_BLOCKS(fld1.size());
    if (numBlocks <= 0)
        return;
    cudaComputeUnaryProductField<nComps><<<numBlocks, NUM_THREADS_PER_BLOCK>>>
    (
        fld1.size(),
        reinterpret_cast<const double*>(fld2.cdata()),
        reinterpret_cast<double*>(fld1.data())
    );
    CHECK_LAST_CUDA_ERROR();
}

template<typename Type>
void Foam::cudaFieldExecutor::divide
(
    deviceField<Type>& fld1,
    const deviceField<scalar>& fld2
) const
{
    const label nComps = pTraits<Type>::nComponents;
    const int numBlocks = SET_NUM_BLOCKS(fld1.size());
    if (numBlocks <= 0)
        return;
    cudaComputeUnaryDivisionField<nComps><<<numBlocks, NUM_THREADS_PER_BLOCK>>>
    (
        fld1.size(),
        reinterpret_cast<const double*>(fld2.cdata()),
        reinterpret_cast<double*>(fld1.data())
    );
    CHECK_LAST_CUDA_ERROR();
}

template<typename Type>
void Foam::cudaFieldExecutor::add
(
    deviceField<Type>& fld,
    const Type& value
) const
{
    const label nComps = pTraits<Type>::nComponents;
    const int numBlocks = SET_NUM_BLOCKS(fld.size());
    const deviceField<Type> tmpValue(1, value);
    if (numBlocks <= 0)
        return;
    cudaComputeOffset<nComps><<<numBlocks, NUM_THREADS_PER_BLOCK>>>
    (
        fld.size(),
        reinterpret_cast<const double*>(tmpValue.cdata()),
        reinterpret_cast<double*>(fld.data())
    );
    CHECK_LAST_CUDA_ERROR();
}

template<typename Type>
void Foam::cudaFieldExecutor::scale
(
    deviceField<Type>& fld,
    const scalar& value
) const
{
    const label nComps = pTraits<Type>::nComponents;
    const int numBlocks = SET_NUM_BLOCKS(fld.size()*nComps);
    if (numBlocks <= 0)
        return;
    cudacomputeScaling<nComps><<<numBlocks, NUM_THREADS_PER_BLOCK>>>
    (
        fld.size(),
        static_cast<double>(value),
        reinterpret_cast<double*>(fld.data())
    );
    CHECK_LAST_CUDA_ERROR();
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
        const int numBlocks = SET_NUM_BLOCKS(fldA.size());
        cudaLerp<nComps><<<numBlocks, NUM_THREADS_PER_BLOCK>>>
        (
            fldA.size(),
            reinterpret_cast<const double *>(fldA.cdata()),
            reinterpret_cast<const double *>(fldB.cdata()),
            fldC.cdata(),
            reinterpret_cast<double *>(fldD.data())
        );
        CHECK_LAST_CUDA_ERROR();
    }
    return;
}

void Foam::cudaFieldExecutor::neg
(
    const deviceField<scalar>& fldA,
    deviceField<scalar>& fldB
) const
{
    const int numBlocks = SET_NUM_BLOCKS(fldA.size());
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

void Foam::cudaFieldExecutor::min
(
    const deviceField<scalar>& fldA,
    scalar& minValue
) const
{
    deviceField<scalar> minValueFld(1);

    // assign min value to first element of the field
    CHECK_CUDA_ERROR(cudaMemcpy(minValueFld.data(),fldA.cdata(),sizeof(scalar),cudaMemcpyDeviceToDevice));
    const label numblocks = SET_NUM_BLOCKS_MULTI(NUM_THREADS_PER_BLOCK,2);

    cudaComputeMinScalar<<<numblocks,NUM_THREADS_PER_BLOCK>>>
    (
        fldA.size(),
        fldA.cdata(),
        minValueFld.data()
    );
    // cudaDeviceSynchronize();
    // CHECK_LAST_CUDA_ERROR();

    minValueFld.copyOut(&minValue, 1);
}

void Foam::cudaFieldExecutor::max
(
    const deviceField<scalar>& fldA,
    scalar& maxValue
) const
{
    deviceField<scalar> maxValueFld(1);

    // assign min value to first element of the field
    CHECK_CUDA_ERROR(cudaMemcpy(maxValueFld.data(),fldA.cdata(),sizeof(scalar),cudaMemcpyDeviceToDevice));
    const label numblocks = SET_NUM_BLOCKS_MULTI(NUM_THREADS_PER_BLOCK,2);

    cudaComputeMaxScalar<<<numblocks,NUM_THREADS_PER_BLOCK>>>
    (
        fldA.size(),
        fldA.cdata(),
        maxValueFld.data()
    );
    // cudaDeviceSynchronize();

    maxValueFld.copyOut(&maxValue, 1);
}

void Foam::cudaFieldExecutor::min
(
    const deviceField<scalar>& fldA,
    scalar val,
    deviceField<scalar>& fldB
) const
{
    const int numBlocks = SET_NUM_BLOCKS(fldA.size());
    const scalar* fldAPtr = fldA.cdata();
    scalar* fldBPtr = fldB.data();
    if (fldA.size()) // This check is made since the function can be called for patches
    {
        cudaMin<<<numBlocks, NUM_THREADS_PER_BLOCK>>>
        (
            fldA.size(),
            val,
            fldAPtr,
            fldBPtr
        );
    }
}

void Foam::cudaFieldExecutor::max
(
    const deviceField<scalar>& fldA,
    scalar  val,
    deviceField<scalar>& fldB
) const
{
    const int numBlocks = SET_NUM_BLOCKS(fldA.size());
    const scalar* fldAPtr = fldA.cdata();
    scalar* fldBPtr = fldB.data();
    if (fldA.size()) // This check is made since the function can be called for patches
    {
        cudaMax<<<numBlocks, NUM_THREADS_PER_BLOCK>>>
        (
            fldA.size(),
            val,
            fldAPtr,
            fldBPtr
        );
    }
}

void Foam::cudaFieldExecutor::max
(
    const deviceField<scalar>& fldA,
    const deviceField<scalar>& fldB,
    deviceField<scalar>& fldC
) const
{
    const int numBlocks = SET_NUM_BLOCKS(fldA.size());
    const scalar* fldAPtr = fldA.cdata();
    const scalar* fldBPtr = fldB.cdata();
    scalar* fldCPtr = fldC.data();
    if (fldA.size()) // This check is made since the function can be called for patches
    {
        cudaMaxField<<<numBlocks, NUM_THREADS_PER_BLOCK>>>
        (
            fldA.size(),
            fldAPtr,
            fldBPtr,
            fldCPtr
        );
    }
}

void Foam::cudaFieldExecutor::min
(
    const deviceField<scalar>& fldA,
    const deviceField<scalar>& fldB,
    deviceField<scalar>& fldC
) const
{
    const int numBlocks = SET_NUM_BLOCKS(fldA.size());
    const scalar* fldAPtr = fldA.cdata();
    const scalar* fldBPtr = fldB.cdata();
    scalar* fldCPtr = fldC.data();
    if (fldA.size()) // This check is made since the function can be called for patches
    {
        cudaMinField<<<numBlocks, NUM_THREADS_PER_BLOCK>>>
        (
            fldA.size(),
            fldAPtr,
            fldBPtr,
            fldCPtr
        );
    }
}

void Foam::cudaFieldExecutor::pos0
(
    const deviceField<scalar>& fldA,
    deviceField<scalar>& fldB
) const
{
    const int numBlocks = SET_NUM_BLOCKS(fldA.size());
    const scalar* fldAPtr = fldA.cdata();
    scalar* fldBPtr = fldB.data();
    if (fldA.size())
    {
        cudaPos0<<<numBlocks, NUM_THREADS_PER_BLOCK>>>
        (
            fldA.size(),
            fldAPtr,
            fldBPtr
        );
    }
}

void Foam::cudaFieldExecutor::pos
(
    const deviceField<scalar>& fldA,
    deviceField<scalar>& fldB
) const
{
    const int numBlocks = SET_NUM_BLOCKS(fldA.size());
    const scalar* fldAPtr = fldA.cdata();
    scalar* fldBPtr = fldB.data();
    if (fldA.size())
    {
        cudaPos<<<numBlocks, NUM_THREADS_PER_BLOCK>>>
        (
            fldA.size(),
            fldAPtr,
            fldBPtr
        );
    }
}

void Foam::cudaFieldExecutor::sqrt
(
    const deviceField<scalar>& fldA,
    deviceField<scalar>& fldB
) const
{
    const int numBlocks = SET_NUM_BLOCKS(fldA.size());
    const scalar* fldAPtr = fldA.cdata();
    scalar* fldBPtr = fldB.data();
    if (fldA.size())
    {
        cudaSqrt<<<numBlocks, NUM_THREADS_PER_BLOCK>>>
        (
            fldA.size(),
            fldAPtr,
            fldBPtr
        );
    }
}
void Foam::cudaFieldExecutor::innerVec
(
    const deviceField<vector>& fld1,
    const deviceField<vector>& fld2,
              deviceField<scalar>& result
) const
{
    const int numBlocks = SET_NUM_BLOCKS(fld1.size());
    if (numBlocks <= 0)
        return;
    cudaComputeInnerProdVec<<<numBlocks, NUM_THREADS_PER_BLOCK>>>
    (
        fld1.size(),
        reinterpret_cast<const double*>(fld1.cdata()),
        reinterpret_cast<const double*>(fld2.cdata()),
        reinterpret_cast<double*>(result.data())
    );
    CHECK_LAST_CUDA_ERROR();
    return;
}

template<typename Type>
void Foam::cudaFieldExecutor::sqrExecutor
(
    const deviceField<Type>& fld,
    deviceField<typename outerProduct1<Type>::type>& res
) const
{
    if (fld.size()) // This check is made since the function can be called for patches
    {
        typedef typename outerProduct1<Type>::type resultType;
        const label nComps = pTraits<Type>::nComponents;
        const int numBlocks = SET_NUM_BLOCKS(fld.size());
        cudaSqrExecutor<nComps><<<numBlocks, NUM_THREADS_PER_BLOCK>>>
        (
            fld.size(),
            reinterpret_cast<const double *>(fld.cdata()),
            reinterpret_cast<double *>(res.data())
        );
        CHECK_LAST_CUDA_ERROR();
    }
}

void Foam::cudaFieldExecutor::constDividedByField
(
    const scalar s,
    deviceField<scalar>& fld
) const
{
    if (fld.size()) // This check is made since the function can be called for patches
    {
        const int numBlocks = SET_NUM_BLOCKS(fld.size());
        cudaConstDividedByField<<<numBlocks, NUM_THREADS_PER_BLOCK>>>
        (
            fld.size(),
            s,
            fld.data()
        );
        CHECK_LAST_CUDA_ERROR();
    }
    return;
}

// * * * * * * * * * * * * * Explicit instantiations  * * * * * * * * * * * //

#define makecudaFieldExecutorFunctions(Type)                                                                           \
template void Foam::cudaFieldExecutor::negate(Foam::deviceField<Type>&) const;                                         \
template void Foam::cudaFieldExecutor::sumProd(const Foam::deviceField<Type>&,                                         \
                                                const Foam::deviceField<Type>&, Foam::scalar&) const;                  \
template void Foam::cudaFieldExecutor::component(const Foam::deviceField<Type>&,                                       \
                                                    Foam::deviceField<typename Foam::deviceField<Type>::cmptType> &,   \
                                                    const Foam::label) const;                                          \
template void Foam::cudaFieldExecutor::replace(Foam::deviceField<Type>&,                                               \
                                                const Foam::deviceField<typename Foam::deviceField<Type>::cmptType>&,  \
                                                const Foam::label) const;                                              \
template void Foam::cudaFieldExecutor::replace(Foam::deviceField<Type>&, const Foam::label, const Foam::scalar) const; \
template void Foam::cudaFieldExecutor::magExecutor(const Foam::deviceField<Type>& fld,                                 \
                                                  Foam::deviceField<typename Foam::typeOfMag<Type>::type>& res) const; \
template void Foam::cudaFieldExecutor::cmptMultiplyExecutor(const Foam::deviceField<Type>& fld1,                       \
                                            const Foam::deviceField<Type>& fld2, Foam::deviceField<Type>& res) const;  \
template void Foam::cudaFieldExecutor::sumMag(const Foam::deviceField<Type>&, Foam::scalar&) const;                    \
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

template void Foam::cudaFieldExecutor::sqrExecutor
(
    const Foam::deviceField<Foam::scalar>& fld,
    Foam::deviceField<typename Foam::outerProduct1<Foam::scalar>::type>& res
) const;
template void Foam::cudaFieldExecutor::sqrExecutor
(
    const Foam::deviceField<Foam::vector>& fld,
    Foam::deviceField<typename Foam::outerProduct1<Foam::vector>::type>& res
) const;

makecudaFieldExecutorFunctions(Foam::scalar)
makecudaFieldExecutorFunctions(Foam::vector)
makecudaFieldExecutorFunctions(Foam::tensor)


// ************************************************************************* //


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

#include "cudaCellLimitedGradExecutor.H"
#include "cudaError.H"
#include "cudaAtomic.H"


// * * * * * * * * * * * * CUDA device Functions  * * * * * * * * * * * * * * //

__device__
void limitFaceCmpt
(
    double* limiter,
    const double maxDelta,
    const double minDelta,
    const double extrapolate
)
{
    double r = 1;

    if (extrapolate > 1.e-20)
    {
        r = maxDelta/extrapolate;
    }
    else if (extrapolate < -1.e-20)
    {
        r = minDelta/extrapolate;
    }
    else
    {
        return;
    }

    // min-mod (unique option)
    atomicMin(limiter, min(r, 1.));
}

// * * * * * * * * * * * * * * * * CUDA Kernels  * * * * * * * * * * * * * * //

__global__
void cudaLimitGradient
(
    const int nCells,
    const double* const limiter,
          double* const gIf
)
{
    const int idx = blockIdx.x * blockDim.x + threadIdx.x;
    const int stride = gridDim.x * blockDim.x;
    for(int celli=idx; celli<nCells; celli+=stride)
    {
        gIf[9*celli+0] = limiter[3*celli+0]*gIf[9*celli+0];
        gIf[9*celli+1] = limiter[3*celli+1]*gIf[9*celli+1];
        gIf[9*celli+2] = limiter[3*celli+2]*gIf[9*celli+2];

        gIf[9*celli+3] = limiter[3*celli+0]*gIf[9*celli+3];
        gIf[9*celli+4] = limiter[3*celli+1]*gIf[9*celli+4];
        gIf[9*celli+5] = limiter[3*celli+2]*gIf[9*celli+5];

        gIf[9*celli+6] = limiter[3*celli+0]*gIf[9*celli+6];
        gIf[9*celli+7] = limiter[3*celli+1]*gIf[9*celli+7];
        gIf[9*celli+8] = limiter[3*celli+2]*gIf[9*celli+8];
    }
}

template <int nComps>
__global__
void cudaComputeMaxMinVsfInternal
(
    const int nFaces,
    const int* const owner,
    const int* const neighbour,
    const double* const vsf,
          double* const maxVsf,
          double* const minVsf
)
{
    const int idx = blockIdx.x * blockDim.x + threadIdx.x;
    const int stride = gridDim.x * blockDim.x;
    for(int facei=idx; facei<nFaces; facei+=stride)
    {
        const int own = owner[facei];
        const int nei = neighbour[facei];

        for(int iComp=0; iComp<nComps; ++iComp)
        {
            atomicMax(&maxVsf[nComps*own+iComp], vsf[nComps*nei+iComp]);
            atomicMin(&minVsf[nComps*own+iComp], vsf[nComps*nei+iComp]);

            atomicMax(&maxVsf[nComps*nei+iComp], vsf[nComps*own+iComp]);
            atomicMin(&minVsf[nComps*nei+iComp], vsf[nComps*own+iComp]);
        }
    }
}

template <int nComps>
__global__
void cudaComputeMaxMinVsfBoundary
(
    const int beginFace,
    const int nPatchFaces,
    const int* const owner,
    const double* const psfNei,
          double* const maxVsf,
          double* const minVsf
)
{
    const int idx = blockIdx.x * blockDim.x + threadIdx.x;
    const int stride = gridDim.x * blockDim.x;
    for(int facei=idx; facei<nPatchFaces; facei+=stride)
    {
        const int own = owner[beginFace + facei];

        for(int iComp=0; iComp<nComps; ++iComp)
        {
            atomicMax(&maxVsf[nComps*own+iComp], psfNei[nComps*facei+iComp]);
            atomicMin(&minVsf[nComps*own+iComp], psfNei[nComps*facei+iComp]);
        }
    }
}

template <int nComps>
__global__
void cudaLimitFaceInternal
(
    const int nInternalFaces,
    const int* const owner,
    const int* const neighbour,
    const double* const Cf,
    const double* const C,
    const double* const maxVsf,
    const double* const minVsf,
    const double* const g,
          double* const limiter
)
{
    const int idx = blockIdx.x * blockDim.x + threadIdx.x;
    const int stride = gridDim.x * blockDim.x;
    for(int facei=idx; facei<nInternalFaces; facei+=stride)
    {
        const int own = owner[facei];
        const int nei = neighbour[facei];

        // owner side
        {
            const double d[3] = {Cf[3*facei+0] - C[3*own+0],
                                 Cf[3*facei+1] - C[3*own+1],
                                 Cf[3*facei+2] - C[3*own+2]};

            for (int iComp=0; iComp<nComps; ++iComp)
            {
                const double extrapolate = d[0] * g[3*nComps*own + iComp + 0] +
                                           d[1] * g[3*nComps*own + iComp + 1*nComps] +
                                           d[2] * g[3*nComps*own + iComp + 2*nComps];

                limitFaceCmpt
                (
                    &limiter[nComps*own + iComp],
                    maxVsf[nComps*own + iComp],
                    minVsf[nComps*own + iComp],
                    extrapolate
                );
            }
        }

        // neighbour side
        {
            const double d[3] = {Cf[3*facei+0] - C[3*nei+0],
                                 Cf[3*facei+1] - C[3*nei+1],
                                 Cf[3*facei+2] - C[3*nei+2]};

            for (int iComp=0; iComp<nComps; ++iComp)
            {
                const double extrapolate = d[0] * g[3*nComps*nei + iComp + 0] +
                                           d[1] * g[3*nComps*nei + iComp + 1*nComps] +
                                           d[2] * g[3*nComps*nei + iComp + 2*nComps];

                limitFaceCmpt
                (
                    &limiter[nComps*nei + iComp],
                    maxVsf[nComps*nei + iComp],
                    minVsf[nComps*nei + iComp],
                    extrapolate
                );
            }
        }
    }
}

template <int nComps>
__global__
void cudaLimitFaceBoundary
(
    const int beginFace,
    const int nPatchFaces,
    const int* const owner,
    const double* const pCf,
    const double* const C,
    const double* const maxVsf,
    const double* const minVsf,
    const double* const g,
          double* const limiter
)
{
    const int idx = blockIdx.x * blockDim.x + threadIdx.x;
    const int stride = gridDim.x * blockDim.x;
    for(int facei=idx; facei<nPatchFaces; facei+=stride)
    {
        const int own = owner[beginFace + facei];

        const double d[3] = {pCf[3*facei+0] - C[3*own+0],
                             pCf[3*facei+1] - C[3*own+1],
                             pCf[3*facei+2] - C[3*own+2]};

        for (int iComp=0; iComp<nComps; ++iComp)
        {
            const double extrapolate = d[0] * g[3*nComps*own + iComp + 0] +
                                       d[1] * g[3*nComps*own + iComp + 1*nComps] +
                                       d[2] * g[3*nComps*own + iComp + 2*nComps];

            limitFaceCmpt
            (
                &limiter[nComps*own + iComp],
                maxVsf[nComps*own + iComp],
                minVsf[nComps*own + iComp],
                extrapolate
            );
        }
    }
}

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

namespace Foam
{

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

namespace fv
{

// * * * * * * * * * * * *  Public Member Functions * * * * * * * * * * * *  //

void cudaCellLimitedGradExecutor::limitGradient
(
    const deviceField<vector>& limiter,
    deviceField<tensor>& gIf
) const
{
    const int numBlocks = SET_NUM_BLOCKS(limiter.size());
    if (numBlocks)
    {
        cudaLimitGradient<<<numBlocks, NUM_THREADS_PER_BLOCK>>>
        (
            limiter.size(),
            reinterpret_cast<const double *>(limiter.cdata()),
            reinterpret_cast<double *>(gIf.data())
        );
    CHECK_LAST_CUDA_ERROR();
    }
    return;
}

template <class Type>
void cudaCellLimitedGradExecutor::computeMaxMinVsfInternal
(
    const label nFaces,
    const deviceField<label>& owner,
    const deviceField<label>& neighbour,
    const deviceField<Type>& vsf,
    deviceField<Type>& maxVsf,
    deviceField<Type>& minVsf
) const
{
    const label nComps = pTraits<Type>::nComponents;
    const int numBlocks = SET_NUM_BLOCKS(nFaces);
    if (numBlocks)
    {
        cudaComputeMaxMinVsfInternal<nComps><<<numBlocks, NUM_THREADS_PER_BLOCK>>>
        (
            nFaces,
            owner.cdata(),
            neighbour.cdata(),
            reinterpret_cast<const double *>(vsf.cdata()),
            reinterpret_cast<double *>(maxVsf.data()),
            reinterpret_cast<double *>(minVsf.data())
        );
    CHECK_LAST_CUDA_ERROR();
    }
    return;
}

template <class Type>
void cudaCellLimitedGradExecutor::computeMaxMinVsfBoundary
(
    const label beginFace,
    const label nPatchFaces,
    const deviceField<label>& owner,
    const deviceField<Type>& psfNei,
    deviceField<Type>& maxVsf,
    deviceField<Type>& minVsf
) const
{
    const label nComps = pTraits<Type>::nComponents;
    const int numBlocks = SET_NUM_BLOCKS(nPatchFaces);
    if (numBlocks)
    {
        cudaComputeMaxMinVsfBoundary<nComps><<<numBlocks, NUM_THREADS_PER_BLOCK>>>
        (
            beginFace,
            nPatchFaces,
            owner.cdata(),
            reinterpret_cast<const double *>(psfNei.cdata()),
            reinterpret_cast<double *>(maxVsf.data()),
            reinterpret_cast<double *>(minVsf.data())
        );
    CHECK_LAST_CUDA_ERROR();
    }
    return;
}

template <class Type>
void cudaCellLimitedGradExecutor::limitFaceInternal
(
    const label nInternalFaces,
    const deviceField<label>& owner,
    const deviceField<label>& neighbour,
    const deviceField<vector>& Cf,
    const deviceField<vector>& C,
    const deviceField<Type>& maxVsf,
    const deviceField<Type>& minVsf,
    const deviceField<typename outerProduct<vector, Type>::type>& g,
    deviceField<Type>& limiter
) const
{
    const label nComps = pTraits<Type>::nComponents;
    const int numBlocks = SET_NUM_BLOCKS(nInternalFaces);
    if (numBlocks)
    {
        cudaLimitFaceInternal<nComps><<<numBlocks, NUM_THREADS_PER_BLOCK>>>
        (
            nInternalFaces,
            owner.cdata(),
            neighbour.cdata(),
            reinterpret_cast<const double *>(Cf.cdata()),
            reinterpret_cast<const double *>(C.cdata()),
            reinterpret_cast<const double *>(maxVsf.cdata()),
            reinterpret_cast<const double *>(minVsf.cdata()),
            reinterpret_cast<const double *>(g.cdata()),
            reinterpret_cast<double *> (limiter.data())
        );
    CHECK_LAST_CUDA_ERROR();
    }
    return;
}

template <class Type>
void cudaCellLimitedGradExecutor::limitFaceBoundary
(
    const label beginFace,
    const label nPatchFaces,
    const deviceField<label>& owner,
    const deviceField<vector>& pCf,
    const deviceField<vector>& C,
    const deviceField<Type>& maxVsf,
    const deviceField<Type>& minVsf,
    const deviceField<typename outerProduct<vector, Type>::type>& g,
    deviceField<Type>& limiter
) const
{
    const label nComps = pTraits<Type>::nComponents;
    const int numBlocks = SET_NUM_BLOCKS(nPatchFaces);
    if (numBlocks)
    {
        cudaLimitFaceBoundary<nComps><<<numBlocks, NUM_THREADS_PER_BLOCK>>>
        (
            beginFace,
            nPatchFaces,
            owner.cdata(),
            reinterpret_cast<const double *>(pCf.cdata()),
            reinterpret_cast<const double *>(C.cdata()),
            reinterpret_cast<const double *>(maxVsf.cdata()),
            reinterpret_cast<const double *>(minVsf.cdata()),
            reinterpret_cast<const double *>(g.cdata()),
            reinterpret_cast<double *> (limiter.data())
        );
    CHECK_LAST_CUDA_ERROR();
    }
    return;
}

// * * * * * * * * * * * *  Explicit instantiations * * * * * * * * * * * *  //

#define makecudaCellLimitedGradExecutor(Type)                            \
    template void cudaCellLimitedGradExecutor::computeMaxMinVsfInternal  \
    (                                                                    \
        const label nFaces,                                              \
        const deviceField<label>& owner,                                 \
        const deviceField<label>& neighbour,                             \
        const deviceField<Type>& vsf,                                    \
        deviceField<Type>& maxVsf,                                       \
        deviceField<Type>& minVsf                                        \
    ) const;                                                             \
    template void cudaCellLimitedGradExecutor::computeMaxMinVsfBoundary  \
    (                                                                    \
        const label beginFace,                                           \
        const label nPatchFaces,                                         \
        const deviceField<label>& owner,                                 \
        const deviceField<Type>& psfNei,                                 \
        deviceField<Type>& maxVsf,                                       \
        deviceField<Type>& minVsf                                        \
    ) const;                                                             \
    template void cudaCellLimitedGradExecutor::limitFaceInternal         \
    (                                                                    \
        const label nInternalFaces,                                      \
        const deviceField<label>& owner,                                 \
        const deviceField<label>& neighbour,                             \
        const deviceField<vector>& Cf,                                   \
        const deviceField<vector>& C,                                    \
        const deviceField<Type>& maxVsf,                                 \
        const deviceField<Type>& minVsf,                                 \
        const deviceField<typename outerProduct<vector, Type>::type>& g, \
        deviceField<Type>& limiter                                       \
    ) const;                                                             \
    template void cudaCellLimitedGradExecutor::limitFaceBoundary         \
    (                                                                    \
        const label beginFace,                                           \
        const label nPatchFaces,                                         \
        const deviceField<label>& owner,                                 \
        const deviceField<vector>& pCf,                                  \
        const deviceField<vector>& C,                                    \
        const deviceField<Type>& maxVsf,                                 \
        const deviceField<Type>& minVsf,                                 \
        const deviceField<typename outerProduct<vector, Type>::type>& g, \
        deviceField<Type>& limiter                                       \
    ) const;

makecudaCellLimitedGradExecutor(scalar)
makecudaCellLimitedGradExecutor(vector)

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

} // End namespace fv

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

} // End namespace Foam

// ************************************************************************* //


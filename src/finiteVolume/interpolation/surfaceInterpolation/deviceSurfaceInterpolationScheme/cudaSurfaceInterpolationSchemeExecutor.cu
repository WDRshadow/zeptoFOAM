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

#include "cudaSurfaceInterpolationSchemeExecutor.H"
#include "cudaError.H"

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
    const int idx = blockIdx.x * blockDim.x + threadIdx.x;
    const int stride = gridDim.x * blockDim.x;
    for(int facei = idx; facei < nInternalFaces; facei += stride)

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
    const int            nBoundaryFaces,
    const double * const vf,
          double * const sf
)
{
    const int idx = blockIdx.x * blockDim.x + threadIdx.x;
    const int stride = gridDim.x * blockDim.x;
    for(int facei = idx; facei < nBoundaryFaces; facei += stride)

    {
        for (int cmpt = 0; cmpt < nComps; ++cmpt)
        {
            sf[cmpt + facei*nComps] = vf[cmpt + facei*nComps];
        }
    }
    return;
}

template <int nComps, int nCompsRes>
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
    const int idx = blockIdx.x * blockDim.x + threadIdx.x;
    const int stride = gridDim.x * blockDim.x;
    for(int facei = idx; facei < nInternalFaces; facei += stride)

    {
        // Extract indices
        int own = owner[facei];
        int nei = neighbour[facei];

        for (int rcmpt=0; rcmpt<nCompsRes; ++rcmpt)
        {
            sf[rcmpt + nCompsRes*facei] = 0.;
            for (int cmpt = 0; cmpt < 3; ++cmpt)
            {
                sf[rcmpt + nCompsRes*facei] += Sf[cmpt + facei*3] *
                        (weights[facei] *
                        (vf[rcmpt + nCompsRes*cmpt + own*nComps] -
                         vf[rcmpt + nCompsRes*cmpt + nei*nComps]) +
                         vf[rcmpt + nCompsRes*cmpt + nei*nComps]) ;
            }
        }
    }
}

template <int nComps,int nCompsRes>
__global__
void cudaDotInterpolateBoundary
(
    const int            nPatchFaces,
    const double * const Sf,
    const double * const vf,
          double * const sf
)
{
    const int idx = blockIdx.x * blockDim.x + threadIdx.x;
    const int stride = gridDim.x * blockDim.x;
    for(int facei = idx; facei < nPatchFaces; facei += stride)

    {
        for (int rcmpt=0; rcmpt<nCompsRes; ++rcmpt)
        {
            sf[rcmpt + nCompsRes*facei] = 0.;
            for (int cmpt = 0; cmpt < 3; ++cmpt)
            {
                sf[rcmpt + nCompsRes*facei] += Sf[cmpt + facei*3] *
                        vf[rcmpt + nCompsRes*cmpt + facei*nComps];
            }
        }
    }
}

template <int nComps,int nCompsRes>
__global__
void cudaDotInterpolateCoupledBoundary
(
    const int            nPatchFaces,
    const double * const Sf,
    const double * const vfInt,
    const double * const vfNei,
    const double * const pLambda,
          double * const sf
)
{
    const int idx = blockIdx.x * blockDim.x + threadIdx.x;
    const int stride = gridDim.x * blockDim.x;
    for(int facei = idx; facei < nPatchFaces; facei += stride)

    {
        const double t = pLambda[facei];
        for (int rcmpt=0; rcmpt<nCompsRes; ++rcmpt)
        {
            sf[rcmpt + nCompsRes*facei] = 0.;
            for (int cmpt = 0; cmpt < 3; ++cmpt)
            {
                const double rightElem = vfNei[rcmpt + nCompsRes*cmpt + facei*nComps]*(1-t) +
                        vfInt[rcmpt + nCompsRes*cmpt + facei*nComps]*t;
                sf[rcmpt + nCompsRes*facei] += Sf[cmpt + facei*3] * rightElem;
            }
        }
    }
}

template <int nComps>
__global__
void cudaInterpolateCoupledBoundary
(
    const int            nPatchFaces,
    const double * const vfInt,
    const double * const vfNei,
    const double * const pLambda,
          double * const sf
)
{
    const int idx = blockIdx.x * blockDim.x + threadIdx.x;
    const int stride = gridDim.x * blockDim.x;
    for(int facei = idx; facei < nPatchFaces; facei += stride)

    {
        const double t = pLambda[facei];
        for (int cmpt = 0; cmpt < nComps; ++cmpt)
        {
            sf[facei*nComps + cmpt] = vfNei[cmpt+facei*nComps]*(1-t) + vfInt[cmpt+facei*nComps]*t;
        }
    }
}

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

namespace Foam
{

// * * * * * * * * * * * * Public Member Functions * * * * * * * * * * * * * //


template<class Type>
void cudaSurfaceInterpolationSchemeExecutor::interpolateInternal
(
    const label nFaces,
    const deviceField<label>& owner,
    const deviceField<label>& neighbour,
    const deviceField<Type>& vfi,
    const deviceField<scalar>& lambda,
    deviceField<Type>& sfi
) const
{
    const label nComps = pTraits<Type>::nComponents;
    int numBlocks = (nFaces + NUM_THREADS_PER_BLOCK - 1) / NUM_THREADS_PER_BLOCK;
    cudaInterpolateInternal<nComps><<<numBlocks, NUM_THREADS_PER_BLOCK>>>
    (
        nFaces,
        owner.cdata(),
        neighbour.cdata(),
        reinterpret_cast<const double *>(vfi.cdata()),
        reinterpret_cast<const double *>(lambda.cdata()),
        reinterpret_cast<double *>(sfi.data())
    );
    CHECK_LAST_CUDA_ERROR();
    return;
}

template<class Type>
void cudaSurfaceInterpolationSchemeExecutor::interpolateBoundary
(
    const label patchSize,
    const deviceField<Type>& pvf,
    deviceField<Type>& psf
) const
{
    if (patchSize)
    {
        int numBlocks = (patchSize + NUM_THREADS_PER_BLOCK - 1) / NUM_THREADS_PER_BLOCK;
        const label nComps = pTraits<Type>::nComponents;

        cudaInterpolateBoundary<nComps><<<numBlocks, NUM_THREADS_PER_BLOCK>>>
        (
            patchSize,
            reinterpret_cast<const double *>(pvf.cdata()),
            reinterpret_cast<double *>(psf.data())
        );
        CHECK_LAST_CUDA_ERROR();
    }
    return;
}

template<class Type>
void cudaSurfaceInterpolationSchemeExecutor::interpolateCoupledBoundary
(
    const label patchSize,
    const deviceField<Type>& pvfInt,
    const deviceField<Type>& pvfNei,
    const deviceField<scalar>& pLambda,
    deviceField<Type>& psf
) const
{
    if (patchSize)
    {
        int numBlocks = (patchSize + NUM_THREADS_PER_BLOCK - 1) / NUM_THREADS_PER_BLOCK;
        const label nComps = pTraits<Type>::nComponents;

        cudaInterpolateCoupledBoundary<nComps><<<numBlocks, NUM_THREADS_PER_BLOCK>>>
        (
            patchSize,
            reinterpret_cast<const double *>(pvfInt.cdata()),
            reinterpret_cast<const double *>(pvfNei.cdata()),
            pLambda.cdata(),
            reinterpret_cast<double *>(psf.data())
        );
        CHECK_LAST_CUDA_ERROR();
    }
    return;
}

template<class Type>
void cudaSurfaceInterpolationSchemeExecutor::dotInterpolateInternal
(
    const label nFaces,
    const deviceField<label>& owner,
    const deviceField<label>& neighbour,
    const deviceField<vector>& Sfi,
    const deviceField<Type>& vfi,
    const deviceField<scalar>& lambda,
    deviceField<typename innerProduct<vector, Type>::type>& sfi
) const
{
    const label nComps = pTraits<Type>::nComponents;
    const label nCompsRes = pTraits<typename Foam::innerProduct<Foam::vector, Type>::type>::nComponents;
    int numBlocks = (nFaces + NUM_THREADS_PER_BLOCK - 1) / NUM_THREADS_PER_BLOCK;
    cudaDotInterpolateInternal<nComps,nCompsRes><<<numBlocks, NUM_THREADS_PER_BLOCK>>>
    (
        nFaces,
        owner.cdata(),
        neighbour.cdata(),
        reinterpret_cast<const double*>(Sfi.cdata()),
        reinterpret_cast<const double*>(vfi.cdata()),
        lambda.cdata(),
        reinterpret_cast<double*>(sfi.data())
    );
    CHECK_LAST_CUDA_ERROR();
    return;
}

template<class Type>
void cudaSurfaceInterpolationSchemeExecutor::dotInterpolateBoundary
(
    const label patchSize,
    const deviceField<vector>& pSf,
    const deviceField<Type>& pvf,
    deviceField<typename innerProduct<vector, Type>::type>& psf
) const
{
    if (patchSize)
    {
        int numBlocks = (patchSize + NUM_THREADS_PER_BLOCK - 1) / NUM_THREADS_PER_BLOCK;
        const label nComps = pTraits<Type>::nComponents;
        const label nCompsRes = pTraits<typename Foam::innerProduct<Foam::vector, Type>::type>::nComponents;

        cudaDotInterpolateBoundary<nComps,nCompsRes><<<numBlocks, NUM_THREADS_PER_BLOCK>>>
        (
            patchSize,
            reinterpret_cast<const double*>(pSf.cdata()),
            reinterpret_cast<const double*>(pvf.cdata()),
            reinterpret_cast<double*>(psf.data())
        );
        CHECK_LAST_CUDA_ERROR();
    }
    return;
}

template<class Type>
void cudaSurfaceInterpolationSchemeExecutor::dotInterpolateCoupledBoundary
(
    const label patchSize,
    const deviceField<vector>& pSf,
    const deviceField<Type>& pvfInt,
    const deviceField<Type>& pvfNei,
    const deviceField<scalar>& pLambda,
    deviceField<typename innerProduct<vector, Type>::type>& psf
) const
{
    if (patchSize)
    {
        int numBlocks = (patchSize + NUM_THREADS_PER_BLOCK - 1) / NUM_THREADS_PER_BLOCK;
        const label nComps = pTraits<Type>::nComponents;
        const label nCompsRes = pTraits<typename Foam::innerProduct<Foam::vector, Type>::type>::nComponents;

        cudaDotInterpolateCoupledBoundary<nComps,nCompsRes><<<numBlocks, NUM_THREADS_PER_BLOCK>>>
        (
            patchSize,
            reinterpret_cast<const double*>(pSf.cdata()),
            reinterpret_cast<const double*>(pvfInt.cdata()),
            reinterpret_cast<const double*>(pvfNei.cdata()),
            pLambda.cdata(),
            reinterpret_cast<double*>(psf.data())
        );
        CHECK_LAST_CUDA_ERROR();
    }
    return;
}

// * * * * * * * * * * * * * Explicit instantiations  * * * * * * * * * * * //

#define makecudaSurfaceInterpolationSchemeExecutorInterpolate(Type)              \
template                                                                         \
void cudaSurfaceInterpolationSchemeExecutor::interpolateInternal<Type>           \
(                                                                                \
    const label nFaces,                                                          \
    const deviceField<label>& owner,                                             \
    const deviceField<label>& neighbour,                                         \
    const deviceField<Type>& vfi,                                                \
    const deviceField<scalar>& lambda,                                           \
    deviceField<Type>& sfi                                                       \
) const;                                                                         \
template                                                                         \
void cudaSurfaceInterpolationSchemeExecutor::interpolateBoundary<Type>           \
(                                                                                \
    const label patchSize,                                                       \
    const deviceField<Type>& pvf,                                                \
    deviceField<Type>& psf                                                       \
) const;                                                                         \
template                                                                         \
void cudaSurfaceInterpolationSchemeExecutor::interpolateCoupledBoundary<Type>    \
(                                                                                \
    const label patchSize,                                                       \
    const deviceField<Type>& pvfInt,                                             \
    const deviceField<Type>& pvfNei,                                             \
    const deviceField<scalar>& pLambda,                                          \
    deviceField<Type>& psf                                                       \
) const;

#define makecudaSurfaceInterpolationSchemeExecutorDotInterpolate(Type)           \
template                                                                         \
void cudaSurfaceInterpolationSchemeExecutor::dotInterpolateInternal<Type>        \
(                                                                                \
    const label nFaces,                                                          \
    const deviceField<label>& owner,                                             \
    const deviceField<label>& neighbour,                                         \
    const deviceField<vector>& Sfi,                                              \
    const deviceField<Type>& vfi,                                                \
    const deviceField<scalar>& pLambda,                                          \
    deviceField<typename innerProduct<vector, Type>::type>& sfi                  \
) const;                                                                         \
template                                                                         \
void cudaSurfaceInterpolationSchemeExecutor::dotInterpolateBoundary<Type>        \
(                                                                                \
    const label patchSize,                                                       \
    const deviceField<vector>& pSf,                                              \
    const deviceField<Type>& pvf,                                                \
    deviceField<typename innerProduct<vector, Type>::type>& psf                  \
) const;                                                                         \
template                                                                         \
void cudaSurfaceInterpolationSchemeExecutor::dotInterpolateCoupledBoundary<Type> \
(                                                                                \
    const label patchSize,                                                       \
    const deviceField<vector>& pSf,                                              \
    const deviceField<Type>& pvfInt,                                             \
    const deviceField<Type>& pvfNei,                                             \
    const deviceField<scalar>& pLambda,                                          \
    deviceField<typename innerProduct<vector, Type>::type>& psf                  \
) const;

makecudaSurfaceInterpolationSchemeExecutorInterpolate(scalar)
makecudaSurfaceInterpolationSchemeExecutorInterpolate(vector)
makecudaSurfaceInterpolationSchemeExecutorInterpolate(tensor)

makecudaSurfaceInterpolationSchemeExecutorDotInterpolate(vector)
makecudaSurfaceInterpolationSchemeExecutorDotInterpolate(tensor)

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

} // End namespace Foam

// ************************************************************************* //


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

#include "cudafvcSurfaceIntegrateExecutor.H"
#include "devicefvcSurfaceIntegrate.H"
#include "fvMesh.H"
#include "extrapolatedCalculatedFvPatchFields.H"
#include "cudaError.H"

// * * * * * * * * * * * * * * * * CUDA Kernels  * * * * * * * * * * * * * * //

template <int nComps>
__global__
void cudaFvcSurfaceIntegrateInternal
(
    const int nInternalFaces,
    const int * const owner,
    const int * const neighbour,
    const double * const ssfi,
    double * const vfi
)
{
    const int idx = blockIdx.x * blockDim.x + threadIdx.x;
    const int stride = gridDim.x * blockDim.x;
    for(int facei = idx; facei < nInternalFaces; facei += stride)

    {
        for (int cmpt = 0; cmpt < nComps; ++cmpt)
        {
            atomicAdd(&vfi[cmpt + owner[facei]*nComps],  ssfi[cmpt + facei*nComps]);
            atomicAdd(&vfi[cmpt + neighbour[facei]*nComps], -ssfi[cmpt + facei*nComps]);
        }
    }
}

template <int nComps>
__global__
void cudaFvcSurfaceIntegrateBoundary
(
    const int beginFace,
    const int patchSize,
    const int * const owner,
    const double * const bssf,
    double * const vfi
)
{
    const int idx = blockIdx.x * blockDim.x + threadIdx.x;
    const int stride = gridDim.x * blockDim.x;
    for(int facei = idx; facei < patchSize; facei += stride)

    {
        for (int cmpt = 0; cmpt < nComps; ++cmpt)
        {
            atomicAdd(&vfi[cmpt + owner[facei + beginFace]*nComps],  bssf[cmpt + facei*nComps]);
        }
    }
}

__global__
void cudafvcSurfaceSumIntegral
(
    const int size,
    const int * const own,
    const int * const neigh,
    const double * const ssf,
    double * vf
)
{
    const int idx = blockIdx.x * blockDim.x + threadIdx.x;
    const int stride = gridDim.x * blockDim.x;
    for(int facei = idx; facei < size; facei += stride)
    {
        atomicAdd(&vf[own[facei]], ssf[facei]);
        atomicAdd(&vf[neigh[facei]], ssf[facei]);
    }
}

__global__
void cudafvcSurfaceSumBoundary
(
    const int size,
    const int * const faceCells,
    const double * const pssf,
    double * vf
)
{
    const int idx = blockIdx.x * blockDim.x + threadIdx.x;
    const int stride = gridDim.x * blockDim.x;
    for(int facei = idx; facei < size; facei += stride)
    {
        atomicAdd(&vf[faceCells[facei]], pssf[facei]);
    }
}

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

namespace Foam
{

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

namespace devicefvc
{

// * * * * * * * * * * * * Public Member Functions * * * * * * * * * * * * * //

template<class Type>
void cudafvcSurfaceIntegrateExecutor::fvcSurfaceIntegrateInternal
(
    const label nInternalFaces,
    const deviceField<label>& owner,
    const deviceField<label>& neighbour,
    const deviceField<Type>& ssfi,
    deviceField<Type>& vfi
) const
{
    const label nComps = pTraits<Type>::nComponents;
    const int numBlocks = SET_NUM_BLOCKS(nInternalFaces);
    cudaFvcSurfaceIntegrateInternal<nComps><<<numBlocks, NUM_THREADS_PER_BLOCK>>>
    (
        nInternalFaces,
        owner.cdata(),
        neighbour.cdata(),
        reinterpret_cast<const double*>(ssfi.cdata()),
        reinterpret_cast<double*>(vfi.data())
    );
    CHECK_LAST_CUDA_ERROR();
    return;
}

template<class Type>
void cudafvcSurfaceIntegrateExecutor::fvcSurfaceIntegrateBoundary
(
    const label beginFace,
    const label patchSize,
    const deviceField<label>& owner,
    const deviceField<Type>& bssf,
    deviceField<Type>& vfi
) const
{
    if (patchSize)
    {
        const label nComps = pTraits<Type>::nComponents;
        const int numBlocks = SET_NUM_BLOCKS(patchSize);
        cudaFvcSurfaceIntegrateBoundary<nComps><<<numBlocks, NUM_THREADS_PER_BLOCK>>>
        (
            beginFace,
            patchSize,
            owner.cdata(),
            reinterpret_cast<const double*>(bssf.cdata()),
            reinterpret_cast<double*>(vfi.data())
        );
        CHECK_LAST_CUDA_ERROR();
    }
    return;
}


template<class Type>
void cudafvcSurfaceIntegrateExecutor::fvcSurfaceSumIntegral
(
    const label nIntFaces,
    const deviceField<label>& own,
    const deviceField<label>& neigh,
    const deviceField<Type>& ssf,
    deviceField<Type>& vf
) const
{
    const int numBlocks = SET_NUM_BLOCKS(nIntFaces);
    if(nIntFaces)
    {
        cudafvcSurfaceSumIntegral<<<numBlocks, NUM_THREADS_PER_BLOCK>>>
        (
            nIntFaces,
            own.cdata(),
            neigh.cdata(),
            reinterpret_cast<const double*>(ssf.cdata()),
            reinterpret_cast<double*>(vf.data())
        );
        CHECK_LAST_CUDA_ERROR();
    }
    return;
}


template<class Type>
void cudafvcSurfaceIntegrateExecutor::fvcSurfaceSumBoundary
(
    const deviceField<label>& faceCells,
    const deviceField<Type>& pssf,
    deviceField<Type>& vf
) const
{
    const label size = faceCells.size();
    const int numBlocks = SET_NUM_BLOCKS(size);
    if(size)
    {
        cudafvcSurfaceSumBoundary<<<numBlocks, NUM_THREADS_PER_BLOCK>>>
        (
            size,
            faceCells.cdata(),
            reinterpret_cast<const double*>(pssf.cdata()),
            reinterpret_cast<double*>(vf.data())
        );
        CHECK_LAST_CUDA_ERROR();
    }
    return;
}

// * * * * * * * * * * * * * Explicit instantiations  * * * * * * * * * * * //

#define makecudafvcSurfaceIntegrateExecutor(Type)                           \
    template                                                                \
    void cudafvcSurfaceIntegrateExecutor::fvcSurfaceIntegrateInternal<Type> \
    (                                                                       \
        const label nInternalFaces,                                         \
        const deviceField<label>& owner,                                    \
        const deviceField<label>& neighbour,                                \
        const deviceField<Type>& ssfi,                                      \
        deviceField<Type>& vfi                                              \
    ) const;                                                                \
    template                                                                \
    void cudafvcSurfaceIntegrateExecutor::fvcSurfaceIntegrateBoundary<Type> \
    (                                                                       \
        const label beginFace,                                              \
        const label patchSize,                                              \
        const deviceField<label>& owner,                                    \
        const deviceField<Type>& bssf,                                      \
        deviceField<Type>& vfi                                              \
    ) const;                                                                \
    template                                                                \
    void cudafvcSurfaceIntegrateExecutor::fvcSurfaceSumIntegral             \
    (                                                                       \
        const label nIntFaces,                                              \
        const deviceField<label>& own,                                      \
        const deviceField<label>& neigh,                                    \
        const deviceField<Type>& ssf,                                       \
        deviceField<Type>& vf                                               \
    ) const;                                                                \
    template                                                                \
    void cudafvcSurfaceIntegrateExecutor::fvcSurfaceSumBoundary             \
    (                                                                       \
        const deviceField<label>& faceCells,                                \
        const deviceField<Type>& pssf,                                      \
        deviceField<Type>& vf                                               \
    ) const;

makecudafvcSurfaceIntegrateExecutor(scalar)
makecudafvcSurfaceIntegrateExecutor(vector)
makecudafvcSurfaceIntegrateExecutor(tensor)

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

}  // End namespace devicefvc

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

} // End namespace Foam

// ************************************************************************* //


/*---------------------------------------------------------------------------*  =========                 |
  \      /  F ield         | OpenFOAM: The Open Source CFD Toolbox
   \    /   O peration     |
    \  /    A nd           | www.openfoam.com
     \/     M anipulation  |
-------------------------------------------------------------------------------
    Copyright (C) 2011-2017 OpenFOAM Foundation
    Copyright (C) 2016-2022 OpenCFD Ltd.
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

#include "cudafvcSurfaceIntegrateExecutor.H"
#include "devicefvcSurfaceIntegrate.H"
#include "fvMesh.H"
#include "extrapolatedCalculatedFvPatchFields.H"
#include "global.cuh"
#include "kernels.H"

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
    int facei = blockIdx.x * blockDim.x + threadIdx.x;
    if (facei < nInternalFaces)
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
    int facei = blockIdx.x * blockDim.x + threadIdx.x;
    if (facei < patchSize)
    {
        for (int cmpt = 0; cmpt < nComps; ++cmpt)
        {
            atomicAdd(&vfi[cmpt + owner[facei + beginFace]*nComps],  bssf[cmpt + facei*nComps]);
        }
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
    int numBlocks = (nInternalFaces + NUM_THREADS_PER_BLOCK - 1) / NUM_THREADS_PER_BLOCK;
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
        int numBlocks = (patchSize + NUM_THREADS_PER_BLOCK - 1) / NUM_THREADS_PER_BLOCK;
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
    ) const;

makecudafvcSurfaceIntegrateExecutor(scalar)
makecudafvcSurfaceIntegrateExecutor(vector)
makecudafvcSurfaceIntegrateExecutor(tensor)

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

}  // End namespace devicefvc

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

} // End namespace Foam

// ************************************************************************* //


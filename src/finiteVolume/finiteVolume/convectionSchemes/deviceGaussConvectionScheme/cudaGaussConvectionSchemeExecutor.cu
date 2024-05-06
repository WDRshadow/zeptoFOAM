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

#include "cudaGaussConvectionSchemeExecutor.H"
#include "kernels.H"
#include "global.cuh"

// * * * * * * * * * * * * * * * * CUDA Kernels  * * * * * * * * * * * * * * //

__global__
void cudaFvmGaussDivInternal
(
    const int            nInternalFaces,
    const int *    const owner,
    const int *    const neighbour,
    const double * const weights,
    const double * const faceFlux,
          double * const diag,
          double * const lower,
                 double * const upper
)
{
    int facei = blockIdx.x * blockDim.x + threadIdx.x;
    if (facei < nInternalFaces)
    {
        lower[facei] = -weights[facei]*faceFlux[facei];
        upper[facei] = lower[facei] + faceFlux[facei];
        atomicAdd(&diag[owner[facei]], -lower[facei]);
        atomicAdd(&diag[neighbour[facei]], -upper[facei]);
    }
}

template <int nComps>
__global__
void cudaFvmGaussDivBoundary
(
    const int            nPatchFaces,
    const int *    const owner,
    const double * const faceFlux,
    const double * const valueInternalCoeffs,
    const double * const valueBoundaryCoeffs,
          double * const internalCoeffs,
          double * const boundaryCoeffs
)
{
    int facei = blockIdx.x * blockDim.x + threadIdx.x;
    if (facei < nPatchFaces)
    {
        for(int iComp=0; iComp<nComps; ++iComp)
        {
            internalCoeffs[iComp + facei*nComps] =  faceFlux[facei] * valueInternalCoeffs[iComp + facei*nComps];
            boundaryCoeffs[iComp + facei*nComps] = -faceFlux[facei] * valueBoundaryCoeffs[iComp + facei*nComps];
        }
    }
}

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

namespace Foam
{

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

namespace fv
{

// * * * * * * * * * * * * Public Member Functions * * * * * * * * * * * * * //

void cudaGaussConvectionSchemeExecutor::fvmGaussDivInternal
(
    const label nIntFaces,
    const deviceField<label>& owner,
    const deviceField<label>& neighbour,
    const deviceField<scalar>& iweights,
    const deviceField<scalar>& ifaceFlux,
    deviceField<scalar>& diag,
    deviceField<scalar>& upper,
    deviceField<scalar>& lower
) const
{
    int numBlocks = (nIntFaces + NUM_THREADS_PER_BLOCK - 1) / NUM_THREADS_PER_BLOCK;
    cudaFvmGaussDivInternal<<<numBlocks, NUM_THREADS_PER_BLOCK>>>
    (
        nIntFaces,
        owner.cdata(),
        neighbour.cdata(),
        iweights.cdata(),
        ifaceFlux.cdata(),
        diag.data(),
        lower.data(),
        upper.data()
    );
    CHECK_LAST_CUDA_ERROR();
    return;
}

template<class Type>
void cudaGaussConvectionSchemeExecutor::fvmGaussDivBoundary
(
    const label nPatchFaces,
    const deviceField<label>& owner,
    const deviceField<scalar>& bfaceFlux,
    const deviceField<Type>& valueInternalCoeffs,
    const deviceField<Type>& valueBoundaryCoeffs,
    deviceField<Type>& internalCoeffs,
    deviceField<Type>& boundaryCoeffs
) const
{
    if (nPatchFaces)
    {
        const label nComps = pTraits<Type>::nComponents;
        int numBlocks = (nPatchFaces + NUM_THREADS_PER_BLOCK - 1) / NUM_THREADS_PER_BLOCK;
        cudaFvmGaussDivBoundary<nComps><<<numBlocks, NUM_THREADS_PER_BLOCK>>>
        (
            nPatchFaces,
            owner.cdata(),
            bfaceFlux.cdata(),
            reinterpret_cast<const double*>(valueInternalCoeffs.cdata()),
            reinterpret_cast<const double*>(valueBoundaryCoeffs.cdata()),
            reinterpret_cast<double*>(internalCoeffs.data()),
            reinterpret_cast<double*>(boundaryCoeffs.data())
        );
        CHECK_LAST_CUDA_ERROR();
    }
    return;
}

// * * * * * * * * * * * * * Explicit instantiations  * * * * * * * * * * * //

#define makefvmCudaGaussDivExecutor(Type)                             \
    template                                                          \
    void cudaGaussConvectionSchemeExecutor::fvmGaussDivBoundary<Type> \
    (                                                                 \
        const label nPatchFaces,                                      \
        const deviceField<label>& owner,                              \
        const deviceField<scalar>& bfaceFlux,                         \
        const deviceField<Type>& valueInternalCoeffs,                 \
        const deviceField<Type>& valueBoundaryCoeffs,                 \
        deviceField<Type>& internalCoeffs,                            \
        deviceField<Type>& boundaryCoeffs                             \
    ) const;

makefvmCudaGaussDivExecutor(scalar)
makefvmCudaGaussDivExecutor(vector)
makefvmCudaGaussDivExecutor(tensor)

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

} // End namespace fv

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

} // End namespace Foam

// ************************************************************************* //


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

#include "cudaGaussLaplacianSchemeExecutor.H"
#include "cudaError.H"

// * * * * * * * * * * * * * * * * CUDA Kernels  * * * * * * * * * * * * * * //

__global__
void cudaFvmLaplacianUncorrectedInternal
(
    const int            nInternalFaces,
    const int *    const owners,
    const int *    const neighs,
    const double * const gamma,
    const double * const deltaCoeffs,
          double * const diag,
          double * const upper
)
{
    const int idx = blockIdx.x * blockDim.x + threadIdx.x;
    const int stride = gridDim.x * blockDim.x;
    for(int facei = idx; facei < nInternalFaces; facei += stride)

    {
        // Get the indices of the previous and the next cell
        int own = owners[facei];
        int nei = neighs[facei];

        // Compute contribution
        double gammaMagSfDeltaCoeffs = gamma[facei]*deltaCoeffs[facei];

        // Assembly contributions
        upper[facei] += gammaMagSfDeltaCoeffs;
        atomicAdd(&diag[own], -gammaMagSfDeltaCoeffs);
        atomicAdd(&diag[nei], -gammaMagSfDeltaCoeffs);
    }

    return;
}

template <int nComps>
__global__
void cudaFvmLaplacianUncorrectedBoundary
(
    const int            size,
    const double * const gamma,
    const double * const gradientInternalCoeffs,
    const double * const gradientBoundaryCoeffs,
          double * const internalCoeffs,
          double * const boundaryCoeffs
)
{
    const int idx = blockIdx.x * blockDim.x + threadIdx.x;
    const int stride = gridDim.x * blockDim.x;
    for(int facei = idx; facei < size; facei += stride)

    {
        double gammaMagSf = gamma[facei];

        for(int cmpt=0; cmpt < nComps; ++cmpt)
        {
            internalCoeffs[cmpt + facei*nComps] +=  gammaMagSf*gradientInternalCoeffs[cmpt + facei*nComps];
            boundaryCoeffs[cmpt + facei*nComps] += -gammaMagSf*gradientBoundaryCoeffs[cmpt + facei*nComps];
        }
    }

    return;
}

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

namespace Foam
{

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

namespace fv
{

// * * * * * * * * * * * * Public Member Functions * * * * * * * * * * * * * //

void cudaGaussLaplacianSchemeExecutor::fvmLaplacianUncorrectedInternal
(
    const label nFaces,
    const deviceField<label>& owner,
    const deviceField<label>& neighbour,
    const deviceField<scalar>& gammaMagSfi,
    const deviceField<scalar>& deltaCoeffsi,
    deviceField<scalar>& diag,
    deviceField<scalar>& upper
) const
{
    int numBlocks = (nFaces + NUM_THREADS_PER_BLOCK - 1) / NUM_THREADS_PER_BLOCK;
    cudaFvmLaplacianUncorrectedInternal<<<numBlocks, NUM_THREADS_PER_BLOCK>>>
    (
        nFaces,
        owner.cdata(),
        neighbour.cdata(),
        gammaMagSfi.cdata(),
        deltaCoeffsi.cdata(),
        diag.data(),
        upper.data()
    );
    CHECK_LAST_CUDA_ERROR();
    return;
}

template<class Type>
void cudaGaussLaplacianSchemeExecutor::fvmLaplacianUncorrectedBoundary
(
    const label patchSize,
    const deviceField<scalar>& gammaMagSfbf,
    const deviceField<Type>& gradientInternalCoeffs,
    const deviceField<Type>& gradientBoundaryCoeffs,
    deviceField<Type>& internalCoeffs,
    deviceField<Type>& boundaryCoeffs
) const
{
    if (patchSize)
    {
        const label nComps = pTraits<Type>::nComponents;
        int numBlocks = (patchSize + NUM_THREADS_PER_BLOCK - 1) / NUM_THREADS_PER_BLOCK;
        cudaFvmLaplacianUncorrectedBoundary<nComps><<<numBlocks, NUM_THREADS_PER_BLOCK>>>
        (
            patchSize,
            gammaMagSfbf.cdata(),
            reinterpret_cast<const double*>(gradientInternalCoeffs.cdata()),
            reinterpret_cast<const double*>(gradientBoundaryCoeffs.cdata()),
            reinterpret_cast<double*>(internalCoeffs.data()),
            reinterpret_cast<double*>(boundaryCoeffs.data())
        );
        CHECK_LAST_CUDA_ERROR();
    }
    return;
}

// * * * * * * * * * * * *  Explicit instantiations * * * * * * * * * * * *  //

#define makecudaGaussLaplacianSchemeExecutor(Type)                               \
    template                                                                     \
    void cudaGaussLaplacianSchemeExecutor::fvmLaplacianUncorrectedBoundary<Type> \
    (                                                                            \
        const label patchSize,                                                   \
        const deviceField<scalar>& gammaMagSfbf,                                 \
        const deviceField<Type>& gradientInternalCoeffs,                         \
        const deviceField<Type>& gradientBoundaryCoeffs,                         \
        deviceField<Type>& internalCoeffs,                                       \
        deviceField<Type>& boundaryCoeffs                                        \
    ) const;

makecudaGaussLaplacianSchemeExecutor(scalar)
makecudaGaussLaplacianSchemeExecutor(vector)

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

} // End namespace fv

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

} // End namespace Foam

// ************************************************************************* //


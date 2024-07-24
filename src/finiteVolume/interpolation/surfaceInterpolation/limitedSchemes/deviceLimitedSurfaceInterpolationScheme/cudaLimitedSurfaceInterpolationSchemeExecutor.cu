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

#include "cudaLimitedSurfaceInterpolationSchemeExecutor.H"
#include "cudaError.H"

// * * * * * * * * * * * * * * * * CUDA Kernels  * * * * * * * * * * * * * * //

__device__
double pos0
(
    const double s
)
{
    return (s >= 0) ? 1 : 0;
}

__global__
void cudaWeights
(
    const int            nFaces,
    const double * const CDweights,
    const double * const faceFlux,
          double * const pWeights
)
{
    const int idx = blockIdx.x * blockDim.x + threadIdx.x;
    const int stride = gridDim.x * blockDim.x;
    for(int facei = idx; facei < nFaces; facei += stride)
    {
       pWeights[facei] =
            pWeights[facei]*CDweights[facei]
          + (1.0 - pWeights[facei])*pos0(faceFlux[facei]); 
    }
}

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

namespace Foam
{

// * * * * * * * * * * * * Public Member Functions * * * * * * * * * * * * * //

void cudaLimitedSurfaceInterpolationSchemeExecutor::weights
(
    const deviceField<scalar>& CDweights,
    const deviceField<scalar>& faceFlux,
    deviceField<scalar>& pWeights
) const
{
    if (faceFlux.size())
    {
        const int numBlocks = SET_NUM_BLOCKS(faceFlux.size());
        cudaWeights<<<numBlocks, NUM_THREADS_PER_BLOCK>>>
        (
            faceFlux.size(),
            reinterpret_cast<const double *>(CDweights.cdata()),
            reinterpret_cast<const double *>(faceFlux.cdata()),
            reinterpret_cast<double *>(pWeights.data())
        );
        CHECK_LAST_CUDA_ERROR();
    }
}

// * * * * * * * * * * * * * Explicit instantiations  * * * * * * * * * * * //

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

} // End namespace Foam

// ************************************************************************* //


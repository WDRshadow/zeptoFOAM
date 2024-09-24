/*---------------------------------------------------------------------------*\
-------------------------------------------------------------------------------
    Copyright (C) 2011 OpenFOAM Foundation
    Copyright (C) 2021 OpenCFD Ltd.
    Copyright (C) 2023-2024 Cineca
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

#include "cudaSnGradSchemeExecutor.H"
#include "deviceSnGradScheme.H"
#include "cudaError.H"

// * * * * * * * * * * * * * * * * CUDA Kernels  * * * * * * * * * * * * * * //

template <int nComps>
__global__
void cudaSnGradInternalFieldExecutor
(
    const int nInternalFaces,
    const int * const owner,
    const int * const neighbour,
    const double * const deltaCoeffs,
    const double * const vfi,
    double * const ssfi
)
{
    const int idx = blockIdx.x * blockDim.x + threadIdx.x;
    const int stride = gridDim.x * blockDim.x;
    for(int facei = idx; facei < nInternalFaces; facei += stride)
    {
        for (int cmpt = 0; cmpt < nComps; ++cmpt)
        {
            ssfi[nComps*facei + cmpt] = deltaCoeffs[facei]*(vfi[nComps*neighbour[facei] + cmpt] - vfi[nComps*owner[facei] + cmpt]);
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

// Compute snGrad
template<class Type>
void cudaSnGradSchemeExecutor::snGradInternalFieldExecutor
(
    const label nInternalFaces,
    const deviceList<label>& owner,
    const deviceList<label>& neighbour,
    const deviceField<scalar>& deltaCoeffs,
    const deviceField<Type>& vfi,
    deviceField<Type>& ssfi
) const
{
    const label nComps = pTraits<Type>::nComponents;
    const int numBlocks = SET_NUM_BLOCKS(nInternalFaces);
    cudaSnGradInternalFieldExecutor<nComps><<<numBlocks, NUM_THREADS_PER_BLOCK>>>
    (
        nInternalFaces,
        owner.cdata(),
        neighbour.cdata(),
        deltaCoeffs.cdata(),
        reinterpret_cast<const double*>(vfi.cdata()),
        reinterpret_cast<double*>(ssfi.data())
    );
    CHECK_LAST_CUDA_ERROR();
    return;
}

// * * * * * * * * * * * * * Explicit instantiations  * * * * * * * * * * * //


#define makeCudaSnGradSchemeExecutor(T)         \
    template void cudaSnGradSchemeExecutor      \
        ::snGradInternalFieldExecutor<T>        \
    (                                           \
        const label nInternalFaces,             \
        const deviceList<label>& owner,         \
        const deviceList<label>& neighbour,     \
        const deviceField<scalar>& deltaCoeffs, \
        const deviceField<T>& vfi,              \
        deviceField<T>& ssfi                    \
    ) const;

makeCudaSnGradSchemeExecutor(scalar);
makeCudaSnGradSchemeExecutor(vector);

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

} // End namespace fv

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

} // End namespace Foam

// ************************************************************************* //

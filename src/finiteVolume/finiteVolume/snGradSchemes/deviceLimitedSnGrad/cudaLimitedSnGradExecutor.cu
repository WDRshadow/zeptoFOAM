/*---------------------------------------------------------------------------*\
-------------------------------------------------------------------------------
    Copyright (C) 2011-2016 OpenFOAM Foundation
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

#include "cudaLimitedSnGradExecutor.H"
#include "deviceLimitedSnGrad.H"
#include "cudaError.H"

// * * * * * * * * * * * * * * * * CUDA Kernels  * * * * * * * * * * * * * * //

template<int nComps>
__global__
void cudaComputeLimiterExecutor
(
    const int size,
    const double small,
    const double limitCoeff,
    const double * const vfSnGrad,
    const double * const corr,
    double * const limiter
)
{
    const int idx = blockIdx.x * blockDim.x + threadIdx.x;
    const int stride = gridDim.x * blockDim.x;
    for (int facei = idx; facei < size; facei += stride)
    {
        double magVfSnGrad = 0.0;
        double magCorr = 0.0;
        for (int cmpt = 0; cmpt < nComps; ++cmpt)
        {
            magVfSnGrad += vfSnGrad[nComps*facei + cmpt]*vfSnGrad[nComps*facei + cmpt];
            magCorr += corr[nComps*facei + cmpt]*corr[nComps*facei + cmpt];
        }
        magVfSnGrad = sqrt(magVfSnGrad);
        magCorr = sqrt(magCorr);
        limiter[facei] = min
        (
            limitCoeff
            *magVfSnGrad
            /(
                (1.0 - limitCoeff)*magCorr
                + small
            ),
            limiter[facei]
        );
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

template<class Type>
void cudaLimitedSnGradExecutor::computeLimiterExecutor
(
    const scalar limitCoeff,
    const deviceGeometricField<Type, fvsPatchField, surfaceMesh>& vfSnGrad,
    const deviceGeometricField<Type, fvsPatchField, surfaceMesh>& corr,
    deviceSurfaceScalarField& limiter
) const
{
    const label nComps = pTraits<Type>::nComponents;

    // Internal field
    const label nInternalFaces = limiter.internalField().size();
    const int numBlocks = SET_NUM_BLOCKS(nInternalFaces);
    cudaComputeLimiterExecutor<nComps><<<numBlocks, NUM_THREADS_PER_BLOCK>>>
    (
        nInternalFaces,
        SMALL,
        limitCoeff,
        reinterpret_cast<const double*>(vfSnGrad.internalField().cdata()),
        reinterpret_cast<const double*>(corr.internalField().cdata()),
        limiter.internalField().data()
    );
    CHECK_LAST_CUDA_ERROR();

    // Patches
    const label nPatches = limiter.boundaryField().numPatches();
    for (label patchi = 0; patchi < nPatches; ++patchi)
    {
        const label nPatchFaces = limiter.boundaryField()[patchi].size();
        if(nPatchFaces)
        {
            const int numBlocks = SET_NUM_BLOCKS(nPatchFaces);
            cudaComputeLimiterExecutor<nComps><<<numBlocks, NUM_THREADS_PER_BLOCK>>>
            (
                nPatchFaces,
                SMALL,
                limitCoeff,
                reinterpret_cast<const double*>(vfSnGrad.boundaryField()[patchi].cdata()),
                reinterpret_cast<const double*>(corr.boundaryField()[patchi].cdata()),
                limiter.boundaryField()[patchi].data()
            );
            CHECK_LAST_CUDA_ERROR();
        }
    }

    return;
}

// * * * * * * * * * * * * * Explicit instantiations  * * * * * * * * * * * //

#define makeCudaLimitedSnGradExecutor(Type)                                      \
    template void cudaLimitedSnGradExecutor::computeLimiterExecutor<Type>       \
    (                                                                           \
        const scalar limitCoeff,                                                \
        const deviceGeometricField<Type, fvsPatchField, surfaceMesh>& vfSnGrad, \
        const deviceGeometricField<Type, fvsPatchField, surfaceMesh>& corr,     \
        deviceSurfaceScalarField& limiter                                       \
    ) const;

makeCudaLimitedSnGradExecutor(scalar);
makeCudaLimitedSnGradExecutor(vector);

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

} // End namespace fv

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

} // End namespace Foam

// ************************************************************************* //


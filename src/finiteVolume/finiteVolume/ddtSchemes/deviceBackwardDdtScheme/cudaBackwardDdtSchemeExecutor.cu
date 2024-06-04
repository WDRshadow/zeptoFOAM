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

#include "cudaBackwardDdtSchemeExecutor.H"
#include "tmp.H"
#include "cudaError.H"

// * * * * * * * * * * * * * * * * CUDA Kernels  * * * * * * * * * * * * * * //

template <int nComps>
__global__
void cudaFvmBackInternal
(
    const int            nCells,
    const double         rDeltaT,
    const double         coefft,
    const double         coefft0,
    const double         coefft00,
    const double * const Vsc,
    const double * const vf0,
    const double * const vf00,
          double * const diag,
          double * const source

)
{
    const int idx = blockIdx.x * blockDim.x + threadIdx.x;
    const int stride = gridDim.x * blockDim.x;
    for(int celli = idx; celli < nCells; celli += stride)

    {
        const double rDeltaTxVsc = rDeltaT * Vsc[celli];
        diag[celli] = coefft*rDeltaTxVsc;
        for (int cmpt=0; cmpt < nComps; ++cmpt)
        {
            source[cmpt + celli*nComps] = rDeltaTxVsc * (
                    coefft0  * vf0[cmpt + celli*nComps] -
                    coefft00 * vf00[cmpt+celli*nComps ]);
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

template<class Type>
void cudaBackwardDdtSchemeExecutor::fvmBackInternal
(
    const scalar rDeltaT,
    const scalar coefft,
    const scalar coefft0,
    const scalar coefft00,
    const deviceGeometricField<Type, fvPatchField, volMesh>& vf,
    deviceFvMatrix<Type>& fvm
) const
{
    // missing old time cell volumes if the mesh is moving
    const label nCells = vf.mesh().nCells();

    const deviceField<scalar>& Vsc = vf.mesh().V();
    const deviceField<Type>& vf0  = vf.oldTime().internalField();
    const deviceField<Type>& vf00 = vf.oldTime().oldTime().internalField();
    deviceField<scalar>& diag = fvm.diag();
    deviceField<Type>& source = fvm.source();

    const label nComps = pTraits<Type>::nComponents;
    int numBlocks = (nCells + NUM_THREADS_PER_BLOCK - 1) / NUM_THREADS_PER_BLOCK;
    cudaFvmBackInternal<nComps><<<numBlocks, NUM_THREADS_PER_BLOCK>>>
    (
        nCells,
        rDeltaT,
        coefft,
        coefft0,
        coefft00,
        Vsc.cdata(),
        reinterpret_cast<const double*>(vf0.cdata()),
        reinterpret_cast<const double*>(vf00.cdata()),
        diag.data(),
        reinterpret_cast<double*>(source.data())
    );
    CHECK_LAST_CUDA_ERROR();

    return;
}

// * * * * * * * * * * * * * Explicit instantiations  * * * * * * * * * * * //

#define makeDeviceBackwardDdtSchemeExecutor(Type)                    \
    template void                                                    \
    cudaBackwardDdtSchemeExecutor::fvmBackInternal<Type>             \
    (                                                                \
        const scalar rDeltaT,                                        \
        const scalar coefft,                                         \
        const scalar coefft0,                                        \
        const scalar coefft00,                                       \
        const deviceGeometricField<Type, fvPatchField, volMesh>& vf, \
        deviceFvMatrix<Type>& fvm                                    \
    ) const;

makeDeviceBackwardDdtSchemeExecutor(scalar)
makeDeviceBackwardDdtSchemeExecutor(vector)

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

} // End namespace fv

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

} // End namespace Foam

// ************************************************************************* //


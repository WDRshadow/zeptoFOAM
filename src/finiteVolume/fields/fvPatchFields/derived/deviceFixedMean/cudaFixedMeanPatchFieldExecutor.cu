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

#include "cudaFixedMeanPatchFieldExecutor.H"
#include "cudaError.H"

// * * * * * * * * * * * * * * * * CUDA Kernels  * * * * * * * * * * * * * * //

template <int nComps>
__global__
void cudaNVUpdate
(
    const int            sizeNV,
    const double * const meanValue,
    const double * const meanValuePsi,
          double * const NV
)
{
    const int idx = blockIdx.x * blockDim.x + threadIdx.x;
    const int stride = gridDim.x * blockDim.x;
    for(int ni = idx; ni < sizeNV; ni += stride)

    {
        for (int j=0; j<nComps; ++j)
        {
            NV[ni*nComps+j] += (meanValue[j] - meanValuePsi[j]);
        }
    }
}

// * * * * * * * * * * * * Public Member Functions * * * * * * * * * * * * * //

template <typename T>
void Foam::cudaFixedMeanPatchFieldExecutor::fixedMeanCalculation
(
    const int sizeNV,
    const deviceField<scalar>& magSf,
    const deviceField<T>& newValues,
    T& meanValuePsiNum,
    scalar& meanValuePsiDen
) const
{
    const label nComps = pTraits<T>::nComponents;
    if (sizeNV > 0)
    {
        meanValuePsiDen = sum
        (
            magSf
        );

	for (label cmpt=0; cmpt<nComps; ++cmpt)
	{
            setComponent(meanValuePsiNum, cmpt) = sumProd
            (
                magSf,
                newValues.component(cmpt).ref()
            );
	}
    }
}

template <typename T>
void Foam::cudaFixedMeanPatchFieldExecutor::NVUpdate
(
    const int sizeNV,
    const deviceField<scalar>& meanValueDevice,
    const deviceField<scalar>& meanValuePsi,
    deviceField<T>& newValues
) const
{
    const label nComps = pTraits<T>::nComponents;
    int numBlocks = sizeNV / NUM_THREADS_PER_BLOCK + (sizeNV % NUM_THREADS_PER_BLOCK > 0 ? 1 : 0);
    if (sizeNV > 0)
    {
        cudaNVUpdate<nComps><<<numBlocks, NUM_THREADS_PER_BLOCK>>>
        (
            sizeNV,
            meanValueDevice.cdata(),
            meanValuePsi.cdata(),
            reinterpret_cast<double*>(newValues.data())
        );
        CHECK_LAST_CUDA_ERROR();
    }
}

// * * * * * * * * * * * * * Explicit instantiations  * * * * * * * * * * * //

#define makeCudaFixedMeanPatchFieldExecutor(T)                                   \
    template void Foam::cudaFixedMeanPatchFieldExecutor::fixedMeanCalculation<T> \
    (                                                                            \
        const int sizeNV,                                                        \
        const deviceField<scalar>& magSf,                                        \
        const deviceField<T>& newValues,                                         \
        T& meanValuePsiNum,                                                      \
        scalar& meanValuePsiDen                                                  \
    ) const;                                                                     \
    template void Foam::cudaFixedMeanPatchFieldExecutor::NVUpdate<T>             \
    (                                                                            \
        const int sizeNV,                                                        \
        const deviceField<scalar>& meanValueDevice,                              \
        const deviceField<scalar>& meanValuePsi,                                 \
        deviceField<T>& newValues                                                \
    ) const;

makeCudaFixedMeanPatchFieldExecutor(Foam::scalar)
makeCudaFixedMeanPatchFieldExecutor(Foam::vector)
makeCudaFixedMeanPatchFieldExecutor(Foam::tensor)

// ************************************************************************* //


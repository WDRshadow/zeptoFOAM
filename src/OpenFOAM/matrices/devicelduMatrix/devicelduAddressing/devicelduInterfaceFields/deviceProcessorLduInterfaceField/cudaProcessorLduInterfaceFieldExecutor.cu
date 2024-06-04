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

#include "cudaProcessorLduInterfaceFieldExecutor.H"
#include "deviceProcessorLduInterfaceField.H"
#include "cudaError.H"

// * * * * * * * * * * * * * * * * CUDA Kernels  * * * * * * * * * * * * * * //


__global__
void cudaTransformCoupleField
(
    const int sizeF,
    const int cmpt,
       const int rank,
    const double * const forwardT,
          double * const result
)
{
    const int idx = blockIdx.x * blockDim.x + threadIdx.x;
    int stride = blockDim.x * gridDim.x;
    for (int i = idx; i < sizeF; i += stride)
    {
        result[i] *= pow(forwardT[i+cmpt+3*cmpt], rank);
    }
}

// * * * * * * * * * * * * Public Member Functions * * * * * * * * * * * * * //

void Foam::cudaProcessorLduInterfaceFieldExecutor::transformCoupleField
(
    const int sizeF,
    const int cCmpt,
    const int rank,
    const deviceField<tensor>& forwardT,
    deviceField<Foam::scalar>& f
) const
{
    int numBlocks = (sizeF + NUM_THREADS_PER_BLOCK - 1) / NUM_THREADS_PER_BLOCK;
    cudaTransformCoupleField<<<numBlocks, NUM_THREADS_PER_BLOCK>>>
    (
        sizeF,
        cCmpt,
        rank,
        reinterpret_cast<const double *>(forwardT.cdata()),
        reinterpret_cast<double *>(f.data())
    );
    CHECK_LAST_CUDA_ERROR();
    return;
}

// * * * * * * * * * * * * * Explicit instantiations  * * * * * * * * * * * //

// ************************************************************************* //


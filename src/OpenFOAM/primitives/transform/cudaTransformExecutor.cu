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

#include "cudaTransformExecutor.H"
#include "cudaError.H"

// * * * * * * * * * * * * * * * * CUDA Kernels  * * * * * * * * * * * * * * //

__global__
void cudaTransformTensorVector
(
    const int sizeF,
    const double * const tt,
          double * const vec
)
{
    const int idx = blockIdx.x * blockDim.x + threadIdx.x;
    int stride = blockDim.x * gridDim.x;
    for (int i = idx; i < sizeF; i += stride)
    {
        const double vxOld = vec[3*i];
        const double vyOld = vec[3*i+1];
        const double vzOld = vec[3*i+2];
        for (int cmpt = 0; cmpt < 3; cmpt++)
        {
            vec[3*i+cmpt] = vxOld*tt[9*i+3*cmpt] + vyOld*tt[9*i+3*cmpt+1]+vzOld*tt[9*i+3*cmpt+2];
        }
    }
}

// * * * * * * * * * * * * Public Member Functions * * * * * * * * * * * * * //

void Foam::cudaTransformExecutor::transformTensorVector
(
    const deviceField<Foam::tensor>& tt,
    deviceField<Foam::vector>& v
) const
{
    const int tensorSize = tt.size();
    const int numBlocks = SET_NUM_BLOCKS(tensorSize);
    if(numBlocks)
    {
        cudaTransformTensorVector<<<numBlocks, NUM_THREADS_PER_BLOCK>>>
        (
            tensorSize,
            reinterpret_cast<const double *>(tt.cdata()),
            reinterpret_cast<double *>(v.data())
        );
        CHECK_LAST_CUDA_ERROR();
    }
    return;
}

// * * * * * * * * * * * * * Explicit instantiations  * * * * * * * * * * * //

// ************************************************************************* //


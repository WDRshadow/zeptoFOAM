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

#include "cudaError.H"
#include "cudaLVSExecutor.H"

// * * * * * * * * * * * * * * * * CUDA Kernels  * * * * * * * * * * * * * * //


__global__
void cudaDivArgLVS
(
    const int            sizeFld,
    const double * const gU,
    const double * const nuEff,
          double * const divArg
)
{
    // TENSOR OP REFERENCE
    // dev2 -> t - 2*sph(t);
    // sph -> 1.0/3.0*(t.xx() + t.yy() + t.zz());
    const int idx = blockIdx.x * blockDim.x + threadIdx.x;
    const int stride = gridDim.x * blockDim.x;
    for(int fldi = idx; fldi < sizeFld; fldi += stride)

    {
        // Get the indices of the previous and the next cell
        double sph2 = 2.0/3.0*(gU[fldi*9+0]+gU[fldi*9+4]+gU[fldi*9+8]);
        double nuCalc = nuEff[fldi];
        divArg[fldi*9 + 0] = nuCalc*(gU[fldi*9 + 0] - sph2);
        divArg[fldi*9 + 1] = nuCalc*(gU[fldi*9 + 3]);
        divArg[fldi*9 + 2] = nuCalc*(gU[fldi*9 + 6]);
        divArg[fldi*9 + 3] = nuCalc*(gU[fldi*9 + 1]);
        divArg[fldi*9 + 4] = nuCalc*(gU[fldi*9 + 4] - sph2);
        divArg[fldi*9 + 5] = nuCalc*(gU[fldi*9 + 7]);
        divArg[fldi*9 + 6] = nuCalc*(gU[fldi*9 + 2]);
        divArg[fldi*9 + 7] = nuCalc*(gU[fldi*9 + 5]);
        divArg[fldi*9 + 8] = nuCalc*(gU[fldi*9 + 8] - sph2);
    }

    return;
}

// * * * * * * * * * * * * Public Member Functions * * * * * * * * * * * * * //

void Foam::cudaLVSExecutor::divArgLVS
(
    const deviceField<scalar>& nuEff,
    const deviceField<tensor>& gradU,
    deviceField<tensor>& divArg
) const
{
    const label size = gradU.size();
    if (size)
    {
        const int numBlocks = SET_NUM_BLOCKS(size);
        cudaDivArgLVS<<<numBlocks, NUM_THREADS_PER_BLOCK>>>
        (
            size,
            reinterpret_cast<const double*>(gradU.cdata()),
            nuEff.cdata(),
            reinterpret_cast<double*>(divArg.data())
        );
        CHECK_LAST_CUDA_ERROR();
    }
    return;
}

// * * * * * * * * * * * * * Explicit instantiations  * * * * * * * * * * * //

// ************************************************************************* //

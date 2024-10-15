/*---------------------------------------------------------------------------*-------------------------------------------------------------------------------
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

#include "cudakOmegaSSTDDESExecutor.H"
#include "cudaError.H"

// * * * * * * * * * * * * * * * * CUDA Kernels  * * * * * * * * * * * * * * //

__global__
void cudaComputeFd
(
    const int    size,
    const double Cd1,
    const double Cd2,
    const double * const r,
          double * const fd
)
{
    const int idx = blockIdx.x * blockDim.x + threadIdx.x;
    const int stride = gridDim.x * blockDim.x;
    for(int i = idx; i < size; i += stride)
    {
        fd[i] = 1. - tanh(pow(Cd1*r[i], Cd2));
    }
}

// * * * * * * * * * * * * Public Member Functions * * * * * * * * * * * * * //

void Foam::cudakOmegaSSTDDESExecutor::fd
(
    scalar Cd1,
    scalar Cd2,
    const deviceVolScalarField& r,
    deviceVolScalarField& fd
) const
{
    const int numBlocks = SET_NUM_BLOCKS(r.internalField().size());
    if (numBlocks <= 0)
        return;

    cudaComputeFd<<<numBlocks, NUM_THREADS_PER_BLOCK>>>
    (
        r.internalField().size(),
        Cd1,
        Cd2,
        r.internalField().cdata(),
        fd.internalField().data()
    );
    CHECK_LAST_CUDA_ERROR();

    label numPatches = r.boundaryField().numPatches();
    for (label patchi=0; patchi<numPatches; ++patchi)
    {
        const int numPatchBlocks = SET_NUM_BLOCKS(r.boundaryField()[patchi].size());
        if (numPatchBlocks <= 0)
            continue;

        cudaComputeFd<<<numPatchBlocks, NUM_THREADS_PER_BLOCK>>>
        (
            r.boundaryField()[patchi].size(),
            Cd1,
            Cd2,
            r.boundaryField()[patchi].cdata(),
            fd.boundaryField()[patchi].data()
        );
        CHECK_LAST_CUDA_ERROR();
    }
}

// * * * * * * * * * * * * * Explicit instantiations  * * * * * * * * * * * //

// ************************************************************************* //


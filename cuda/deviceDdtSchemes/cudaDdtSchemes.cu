/*---------------------------------------------------------------------------*\
  =========                 |
  \\      /  F ield         | OpenFOAM: The Open Source CFD Toolbox
   \\    /   O peration     |
    \\  /    A nd           | www.openfoam.com
     \\/     M anipulation  |
-------------------------------------------------------------------------------
    Copyright (C) 2011-2016 OpenFOAM Foundation
    Copyright (C) 2017-2022 OpenCFD Ltd.
    Copyright (C) 2022-2023 Cineca
-------------------------------------------------------------------------------
License
    This file is part of OpenFOAM.

    OpenFOAM is free software: you can redistribute it and/or modify it
    under the terms of the GNU General Public License as published by
    the Free Software Foundation, either version 3 of the License, or
    (at your option) any later version.

    OpenFOAM is distributed in the hope that it will be useful, but WITHOUT
    ANY WARRANTY; without even the implied warranty of MERCHANTABILITY or
    FITNESS FOR A PARTICULAR PURPOSE.  See the GNU General Public License
    for more details.

    You should have received a copy of the GNU General Public License
    along with OpenFOAM.  If not, see <http://www.gnu.org/licenses/>.

\*---------------------------------------------------------------------------*/


#ifdef have_cuda
// ************************************************************************* //

#include "cudaDdtSchemes.cuh"

// * * * * * * * * * * * * * * * * CUDA Kernels  * * * * * * * * * * * * * * //

template <int nComps>
__global__
void fvmDdt_internalCells_kernel
(
    const int            nCells,
    const double         rDeltaT,
    const double * const Vsc,
    const double * const vfold,
          double *       diag,
          double *       source

)
{
    int iCell = blockIdx.x * blockDim.x + threadIdx.x;
    if (iCell < nCells)
    {
	const double rDeltaTxVsc = rDeltaT * Vsc[iCell];
	diag[iCell] = rDeltaTxVsc;
	for (int iComp=0; iComp<nComps; ++iComp)
	{
	    source[iComp + iCell*nComps] = rDeltaTxVsc * vfold[iComp + iCell*nComps];
	}
    }
    return;
}

// * * * * * * * * * * * * * *  Wrapper functions * * * * * * * * * * * * * * //

template <int nComps>
void cudaKernels::fvmDdt_internalCells
(
    const int            nCells,
    const double         rDeltaT,
    const double * const Vsc,
    const double * const vfold,
          double *       diag,
          double *       source
)
{
    int numBlocks       = nInternalFaces / NUM_THREADS_PER_BLOCK + 1;
    fvmDdt_internalCells_kernel<nComps><<<numBlocks, NUM_THREADS_PER_BLOCK>>>
    (
        nCells,
        rDeltaT,
        Vsc,
        vfold,
        diag,
        source
    );
    CHECK_LAST_CUDA_ERROR();
    return;
}

// ************************************************************************* //
// Explicit instantation

template void cudaKernels::fvmDdt_internalCells<1>
(
    const int            nCells,
    const double         rDeltaT,
    const double * const Vsc,
    const double * const vfold,
          double *       diag,
          double *       source
);

template void cudaKernels::fvmDdt_internalCells<3>
(
    const int            nCells,
    const double         rDeltaT,
    const double * const Vsc,
    const double * const vfold,
          double *       diag,
          double *       source
);

template __global__ void fvmDdt_internalCells_kernel<1>
(
    const int            nCells,
    const double         rDeltaT,
    const double * const Vsc,
    const double * const vfold,
          double *       diag,
          double *       source

);

template __global__ void fvmDdt_internalCells_kernel<3>
(
    const int            nCells,
    const double         rDeltaT,
    const double * const Vsc,
    const double * const vfold,
          double *       diag,
          double *       source

);

// ************************************************************************* //
#endif

// ************************************************************************* //

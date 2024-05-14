/*---------------------------------------------------------------------------*  =========                 |
  \      /  F ield         | OpenFOAM: The Open Source CFD Toolbox
   \    /   O peration     |
    \  /    A nd           | www.openfoam.com
     \/     M anipulation  |
-------------------------------------------------------------------------------
    Copyright (C) 2011-2017 OpenFOAM Foundation
    Copyright (C) 2016-2022 OpenCFD Ltd.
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

#include "cudaProcessorLduInterfaceFieldExecutor.H"
#include "deviceProcessorLduInterfaceField.H"
#include "kernels.H"
#include "global.cuh"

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
    for (int i = blockIdx.x * blockDim.x + threadIdx.x;
         i < sizeF;
         i += blockDim.x * gridDim.x)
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
    deviceSynchronize();
    return;
}

// * * * * * * * * * * * * * Explicit instantiations  * * * * * * * * * * * //

// ************************************************************************* //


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

#include "cudaAdjustPhiExecutor.H"
#include "global.cuh"
#include "kernels.H"

// * * * * * * * * * * * * * * * * CUDA Kernels  * * * * * * * * * * * * * * //

__global__
void cudaMassInOut
(
    const int nPatchFaces,
    const double * const phiPtr,
    double * const massIn,
    double * const massOut
)
{
    __shared__ double massInTemp[NUM_THREADS_PER_BLOCK];
    __shared__ double massOutTemp[NUM_THREADS_PER_BLOCK];
    int facei    = blockIdx.x * blockDim.x + threadIdx.x;
    int faceiLoc = threadIdx.x;
    massInTemp[faceiLoc] = 0.0;
    massOutTemp[faceiLoc] = 0.0;
    if (facei < nPatchFaces)
    {
        if (phiPtr[facei] < 0.0)
        {
            massInTemp[faceiLoc] -= phiPtr[facei];
        }
        else
        {
            massOutTemp[faceiLoc] += phiPtr[facei];
        }
        __syncthreads();

        if (faceiLoc == 0)
        {
            double massInSum = 0;
            double massOutSum = 0;
            for (int iThread = 0; iThread < NUM_THREADS_PER_BLOCK; ++iThread)
            {
                massInSum += massInTemp[iThread];
                massOutSum += massOutTemp[iThread];
            }
            atomicAdd(massIn, massInSum);
            atomicAdd(massOut, massOutSum);
        }
    }
}

__global__
void cudaAdjustPhi
(
    const int nPatchFaces,
    const double massCorr,
    double * const phiPtr
)
{
    int facei    = blockIdx.x * blockDim.x + threadIdx.x;
    if (facei < nPatchFaces)
    {
        phiPtr[facei] *= massCorr;
    }
}

// * * * * * * * * * * * * Public Member Functions * * * * * * * * * * * * * //

void Foam::cudaAdjustPhiExecutor::massInOut
(
    const label nPatchFaces,
    const deviceField<scalar>& pphi,
    scalar& massIn,
    scalar& massOut
) const
{
    if (nPatchFaces)
    {
        deviceField<scalar> massInFld(1, 0.0);
        deviceField<scalar> massOutFld(1, 0.0);
        massInFld.copyIn(&massIn);
        massOutFld.copyIn(&massOut);
        const label numBlocks = (nPatchFaces + NUM_THREADS_PER_BLOCK - 1) / NUM_THREADS_PER_BLOCK;
        cudaMassInOut<<<numBlocks, NUM_THREADS_PER_BLOCK>>>
        (
            nPatchFaces,
            pphi.cdata(),
            massInFld.data(),
            massOutFld.data()
        );
        CHECK_LAST_CUDA_ERROR();
        deviceSynchronize();
        massInFld.copyOut(&massIn);
        massOutFld.copyOut(&massOut);
    }
    return;
}

void Foam::cudaAdjustPhiExecutor::adjustPhi
(
    const label nPatchFaces,
    const scalar massCorr,
    deviceField<scalar>& pphi
) const
{
    if (nPatchFaces)
    {
        const int numBlocks = (nPatchFaces + NUM_THREADS_PER_BLOCK - 1) / NUM_THREADS_PER_BLOCK;
        cudaAdjustPhi<<<numBlocks, NUM_THREADS_PER_BLOCK>>>
        (
            nPatchFaces,
            massCorr,
            pphi.data()
        );
    }
    return;
}

// * * * * * * * * * * * * * Explicit instantiations  * * * * * * * * * * * //

// ************************************************************************* //


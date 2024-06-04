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

#include "cudaAdjustPhiExecutor.H"
#include "cudaError.H"
#include "reduction.H"

// * * * * * * * * * * * * * * * * CUDA Kernels  * * * * * * * * * * * * * * //

__global__ // CUDA_REDUCTION_NEW
void cudaMassInOut
(
    const int size,
    const double * const phiPtr,
    double * const massIn,
    double * const massOut
)
{
    int id  = blockIdx.x * blockDim.x + threadIdx.x;
    int tid = threadIdx.x;
    const int blockSize = NUM_THREADS_PER_BLOCK;

    __shared__ double massInTemp[NUM_THREADS_PER_BLOCK];
    __shared__ double massOutTemp[NUM_THREADS_PER_BLOCK];
    massInTemp[tid] = 0.0;
    massOutTemp[tid] = 0.0;

    if (id < size)
    {
        if (phiPtr[id] < 0.0)
        {
            massInTemp[tid] -= phiPtr[id];
        }
        else
        {
            massOutTemp[tid] += phiPtr[id];
        }

        __syncthreads();

        // mass out

        if (blockSize >= 512) { if (tid < 256) { massInTemp[tid] += massInTemp[tid + 256]; } __syncthreads(); }
        if (blockSize >= 256) { if (tid < 128) { massInTemp[tid] += massInTemp[tid + 128]; } __syncthreads(); }
        if (blockSize >= 128) { if (tid < 64)  { massInTemp[tid] += massInTemp[tid + 64];  } __syncthreads(); }

        if (tid < 32)
        {
            warpReduce<blockSize>(massInTemp, tid);
        }

        if (tid == 0)
        {
            atomicAdd(massIn, massInTemp[0]);
        }

	// mass in

        if (blockSize >= 512) { if (tid < 256) { massOutTemp[tid] += massOutTemp[tid + 256]; } __syncthreads(); }
        if (blockSize >= 256) { if (tid < 128) { massOutTemp[tid] += massOutTemp[tid + 128]; } __syncthreads(); }
        if (blockSize >= 128) { if (tid < 64)  { massOutTemp[tid] += massOutTemp[tid + 64];  } __syncthreads(); }

        if (tid < 32)
        {
	    warpReduce<blockSize>(massOutTemp, tid);
        }

        if (tid == 0)
        {
            atomicAdd(massOut, massOutTemp[0]);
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
    const int idx = blockIdx.x * blockDim.x + threadIdx.x;
    const int stride = gridDim.x * blockDim.x;
    for(int facei    = idx; facei    < nPatchFaces; facei    += stride)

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
        const label numBlocks = (nPatchFaces + 2*NUM_THREADS_PER_BLOCK - 1) / (2*NUM_THREADS_PER_BLOCK); // CUDA_REDUCTION_NEW
        cudaMassInOut<<<numBlocks, NUM_THREADS_PER_BLOCK>>>
        (
            nPatchFaces,
            pphi.cdata(),
            massInFld.data(),
            massOutFld.data()
        );
        CHECK_LAST_CUDA_ERROR();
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


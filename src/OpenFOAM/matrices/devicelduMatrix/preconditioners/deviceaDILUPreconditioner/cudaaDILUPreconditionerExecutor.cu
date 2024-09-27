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

#include "cudaaDILUPreconditionerExecutor.H"
#include "deviceaDILUPreconditioner.H"
#include "cudaError.H"

// * * * * * * * * * * * * * * * * CUDA Kernels  * * * * * * * * * * * * * * //

__global__
void cudaCalcReciprocalDExecutor
(
    const int nFaces,
    const int * const uPtr,
    const int * const lPtr,
    const double * const upperPtr,
    const double * const lowerPtr,
    const double * const rDPtr,
    double * const rDTmpPtr
)
{
    const int idx = blockIdx.x * blockDim.x + threadIdx.x;
    const int stride = gridDim.x * blockDim.x;
    for(int face = idx; face < nFaces; face += stride)
    {
        atomicAdd(&rDTmpPtr[uPtr[face]],
            -upperPtr[face]*lowerPtr[face]/rDPtr[lPtr[face]]);
    }
    return;
}

__global__
void cudaaDILUPreconditionExecutor
(
    const int nFaces,
    const int * const selfPtr,
    const int * const leftPtr,
    const double * const matPtr,
    const double * const wPtr,
    const double * const rDPtr,
    double * const wTmpPtr
)
{
    const int idx = blockIdx.x * blockDim.x + threadIdx.x;
    const int stride = gridDim.x * blockDim.x;
    for(int face = idx; face < nFaces; face += stride)
    {
        atomicAdd(&wTmpPtr[selfPtr[face]],
            -rDPtr[selfPtr[face]]*matPtr[face]*wPtr[leftPtr[face]]);
    }
    return;
}

__global__
void cudaaDILUPreconditionOrderedExecutor
(
    const int nFaces,
    const int * const selfPtr,
    const int * const leftPtr,
    const int * const facePtr,
    const double * const matPtr,
    const double * const wPtr,
    const double * const rDPtr,
    double * const wTmpPtr
)
{
    const int idx = blockIdx.x * blockDim.x + threadIdx.x;
    const int stride = gridDim.x * blockDim.x;
    for(int face = idx; face < nFaces; face += stride)
    {
        const int sface = facePtr[face];
        atomicAdd(&wTmpPtr[selfPtr[sface]],
            -rDPtr[selfPtr[sface]]*matPtr[sface]*wPtr[leftPtr[sface]]);
    }
    return;
}

// * * * * * * * * * * * * Public Member Functions * * * * * * * * * * * * * //

// Sample executor

void Foam::cudaaDILUPreconditionerExecutor::calcReciprocalDExecutor
(
    const deviceList<label>& upperAddr,
    const deviceList<label>& lowerAddr,
    const deviceField<scalar>& upper,
    const deviceField<scalar>& lower,
    const deviceField<scalar>& rD,
    deviceField<scalar>& rDTmp
) const
{
    const label nFaces = upper.size();
    const int numBlocks = SET_NUM_BLOCKS(nFaces);
    cudaCalcReciprocalDExecutor<<<numBlocks, NUM_THREADS_PER_BLOCK>>>
    (
        nFaces,
        upperAddr.cdata(),
        lowerAddr.cdata(),
        upper.cdata(),
        lower.cdata(),
        rD.cdata(),
        rDTmp.data()
    );
    CHECK_LAST_CUDA_ERROR();
    return;
}

void Foam::cudaaDILUPreconditionerExecutor::aDILUPreconditionExecutor
(
    const deviceList<label>& selfAddr,
    const deviceList<label>& leftAddr,
    const deviceField<scalar>& mat,
    const deviceField<scalar>& w,
    const deviceField<scalar>& rD,
    deviceField<scalar>& wTmp
) const
{
    const label nFaces = mat.size();
    const int numBlocks = SET_NUM_BLOCKS(nFaces);
    cudaaDILUPreconditionExecutor<<<numBlocks, NUM_THREADS_PER_BLOCK>>>
    (
        nFaces,
        selfAddr.cdata(),
        leftAddr.cdata(),
        mat.cdata(),
        w.cdata(),
        rD.cdata(),
        wTmp.data()
    );
    CHECK_LAST_CUDA_ERROR();
    return;
}

void Foam::cudaaDILUPreconditionerExecutor::aDILUPreconditionOrderedExecutor
(
    const deviceList<label>& selfAddr,
    const deviceList<label>& leftAddr,
    const deviceList<label>& faceAddr,
    const deviceField<scalar>& mat,
    const deviceField<scalar>& w,
    const deviceField<scalar>& rD,
    deviceField<scalar>& wTmp
) const
{
    const label nFaces = mat.size();
    const int numBlocks = SET_NUM_BLOCKS(nFaces);
    cudaaDILUPreconditionOrderedExecutor<<<numBlocks, NUM_THREADS_PER_BLOCK>>>
    (
        nFaces,
        selfAddr.cdata(),
        leftAddr.cdata(),
        faceAddr.cdata(),
        mat.cdata(),
        w.cdata(),
        rD.cdata(),
        wTmp.data()
    );
    CHECK_LAST_CUDA_ERROR();
    return;
}

// * * * * * * * * * * * * * Explicit instantiations  * * * * * * * * * * * //

// ************************************************************************* //


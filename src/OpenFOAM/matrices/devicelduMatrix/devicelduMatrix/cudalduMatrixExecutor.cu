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

#include "cudalduMatrixExecutor.H"
#include "devicelduMatrix.H"
#include "cudaError.H"
#include "reduction.H"

// * * * * * * * * * * * * * * * * CUDA Kernels  * * * * * * * * * * * * * * //

__global__
void cudaComputeSumDiag
(
    const int nInternalFaces,
    const int * const owner,
    const int * const neighbour,
    const double * const upper,
    const double * const lower,
    double * const diag
)
{
    const int idx = blockIdx.x * blockDim.x + threadIdx.x;
    const int stride = gridDim.x * blockDim.x;
    for(int facei=idx; facei<nInternalFaces; facei+=stride)
    {
        int own = owner[facei];
        int nei = neighbour[facei];
        atomicAdd(&diag[own], upper[facei]);
        atomicAdd(&diag[nei], lower[facei]);
    }
}

__global__
void cudaComputeNegSumDiag
(
    const int nInternalFaces,
    const int * const owner,
    const int * const neighbour,
    const double * const upper,
    const double * const lower,
    double * const diag
)
{
    const int idx = blockIdx.x * blockDim.x + threadIdx.x;
    const int stride = gridDim.x * blockDim.x;
    for(int facei=idx; facei<nInternalFaces; facei+=stride)
    {
        int own = owner[facei];
        int nei = neighbour[facei];
        atomicAdd(&diag[own], -upper[facei]);
        atomicAdd(&diag[nei], -lower[facei]);
    }
}

__global__
void cudaComputeSumMagOffDiag
(
    const int nInternalFaces,
    const int * const owner,
    const int * const neighbour,
    const double * const upper,
    const double * const lower,
    double * const sumOff
)
{
    const int idx = blockIdx.x * blockDim.x + threadIdx.x;
    const int stride = gridDim.x * blockDim.x;
    for(int facei=idx; facei<nInternalFaces; facei+=stride)
    {
        int own = owner[facei];
        int nei = neighbour[facei];
        atomicAdd(&sumOff[own], fabs(upper[facei]));
        atomicAdd(&sumOff[nei], fabs(lower[facei]));
    }
}

__global__
void cudaComputeSumAInterfaces
(
    const int beginFace,
    const int patchSize,
    const int * const owner,
    const double * const intBouCoeffs,
    double * const sumA
)
{
    const int idx = blockIdx.x * blockDim.x + threadIdx.x;
    const int stride = gridDim.x * blockDim.x;
    for(int facei = idx; facei < patchSize; facei += stride)

    {
        int own = owner[facei + beginFace];
        atomicAdd(&sumA[own],-intBouCoeffs[facei]);
    }
}

__global__
void cudaComputeAmulDiag
(
    const int nCells,
    const double * const diag,
    const double * const psi,
    double * const Apsi
)
{
    const int idx = blockIdx.x * blockDim.x + threadIdx.x;
    const int stride = gridDim.x * blockDim.x;
    for(int celli = idx; celli < nCells; celli += stride)

    {
        Apsi[celli] = diag[celli]*psi[celli];
    }
}

__global__
void cudaComputeAmulOffDiag
(
    const int nInternalFaces,
    const int * const owner,
    const int * const neighbour,
    const double * const upper,
    const double * const lower,
    const double * const psi,
    double * const Apsi
)
{
    const int idx = blockIdx.x * blockDim.x + threadIdx.x;
    const int stride = gridDim.x * blockDim.x;
    for(int facei = idx; facei < nInternalFaces; facei += stride)

    {
        int own = owner[facei];
        int nei = neighbour[facei];
        atomicAdd(&Apsi[own], upper[facei]*psi[nei]);
        atomicAdd(&Apsi[nei], lower[facei]*psi[own]);
    }
}

__global__
void cudaComputeNormFactor
(
    const int size,
    const double * const Apsi,
    const double * const avgPsiSumA,
    const double * const source,
    double * const normFactor
)
{
    const int blockSize = NUM_THREADS_PER_BLOCK;
    __shared__ double sdata[NUM_THREADS_PER_BLOCK];
    const int idx = 2 * blockIdx.x * blockDim.x + threadIdx.x;
    const int stride = 2 * gridDim.x * blockDim.x;
    const int tid = threadIdx.x;
    sdata[tid] = 0.0;
    for (int id = idx; id < size; id += stride)
    {
        int idplusoffset = id + blockDim.x;
        if (idplusoffset < size)
        {
            sdata[tid] = std::abs(Apsi[id]   - avgPsiSumA[id]) +
                         std::abs(source[id] - avgPsiSumA[id]) +
                         std::abs(Apsi[idplusoffset]   - avgPsiSumA[idplusoffset]) +
                         std::abs(source[idplusoffset] - avgPsiSumA[idplusoffset]);
        }
        else
        {
            sdata[tid] = std::abs(Apsi[id]   - avgPsiSumA[id]) +
                         std::abs(source[id] - avgPsiSumA[id]);
        }

        __syncthreads();

        if (blockSize >= 512) { if (tid < 256) { sdata[tid] += sdata[tid + 256]; } __syncthreads(); }
        if (blockSize >= 256) { if (tid < 128) { sdata[tid] += sdata[tid + 128]; } __syncthreads(); }
        if (blockSize >= 128) { if (tid < 64)  { sdata[tid] += sdata[tid + 64];  } __syncthreads(); }

        if (tid < 32)
        {
            warpReduce<blockSize>(sdata, tid);
        }

        if (tid == 0)
        {
            atomicAdd(normFactor, sdata[0]);
        }
    }
}

template<int nComps>
__global__
void cudaComputeH
(
    const int nInternalFaces,
    const int* const uPtr,
    const int* const lPtr,
    const double* const lowerPtr,
    const double* const upperPtr,
    const double* const psiPtr,
          double* const HpsiPtr
)
{
    const int idx = blockIdx.x * blockDim.x + threadIdx.x;
    const int stride = gridDim.x * blockDim.x;
    for(int facei = idx; facei < nInternalFaces; facei += stride)

    {
        for (int cmpt = 0; cmpt < nComps; ++cmpt)
        {
            atomicAdd(&HpsiPtr[cmpt + nComps*uPtr[facei]], -lowerPtr[facei]*psiPtr[cmpt + nComps*lPtr[facei]]);
            atomicAdd(&HpsiPtr[cmpt + nComps*lPtr[facei]], -upperPtr[facei]*psiPtr[cmpt + nComps*uPtr[facei]]);
        }
    }
}

__global__
void cudaComputeH1
(
    const int nInternalFaces,
    const int* const uPtr,
    const int* const lPtr,
    const double* const lowerPtr,
    const double* const upperPtr,
          double* const H1Ptr
)
{
    const int idx = blockIdx.x * blockDim.x + threadIdx.x;
    const int stride = gridDim.x * blockDim.x;
    for(int facei = idx; facei < nInternalFaces; facei += stride)
    {
        atomicAdd(&H1Ptr[uPtr[facei]], -lowerPtr[facei]);
        atomicAdd(&H1Ptr[lPtr[facei]], -upperPtr[facei]);
    }
}

template<int nComps>
__global__
void cudaComputeFaceH
(
    const int nInternalFaces,
    const int* const uPtr,
    const int* const lPtr,
    const double* const lowerPtr,
    const double* const upperPtr,
    const double* const psiPtr,
          double* const faceHpsiPtr
)
{
    const int idx = blockIdx.x * blockDim.x + threadIdx.x;
    const int stride = gridDim.x * blockDim.x;
    for(int facei = idx; facei < nInternalFaces; facei += stride)

    {
        for (int cmpt = 0; cmpt < nComps; ++cmpt)
        {
            faceHpsiPtr[cmpt + nComps*facei] =
                upperPtr[facei]*psiPtr[cmpt + nComps*uPtr[facei]]
              - lowerPtr[facei]*psiPtr[cmpt + nComps*lPtr[facei]];
        }
    }
}

// * * * * * * * * * * * * Public Member Functions * * * * * * * * * * * * * //

void Foam::cudalduMatrixExecutor::computeSumDiag
(
    const devicelduMatrix& matrix,
    deviceField<scalar>& diag
) const
{
    const label nFaces = matrix.mesh().nInternalFaces();
    const deviceField<label>& owner = matrix.mesh().owner();
    const deviceField<label>& neighbour = matrix.mesh().neighbour();
    const deviceField<scalar>& upper = matrix.upper();
    const deviceField<scalar>& lower = matrix.lower();
    const int numBlocks = SET_NUM_BLOCKS(nFaces);
    cudaComputeSumDiag<<<numBlocks, NUM_THREADS_PER_BLOCK>>>
    (
        nFaces,
        owner.cdata(),
        neighbour.cdata(),
        upper.cdata(),
        lower.cdata(),
        diag.data()
    );
    CHECK_LAST_CUDA_ERROR();
}

void Foam::cudalduMatrixExecutor::computeNegSumDiag
(
    const devicelduMatrix& matrix,
    deviceField<scalar>& diag
) const
{
    const label nFaces = matrix.mesh().nInternalFaces();
    const deviceField<label>& owner = matrix.mesh().owner();
    const deviceField<label>& neighbour = matrix.mesh().neighbour();
    const deviceField<scalar>& upper = matrix.upper();
    const deviceField<scalar>& lower = matrix.lower();
    const int numBlocks = SET_NUM_BLOCKS(nFaces);
    cudaComputeNegSumDiag<<<numBlocks, NUM_THREADS_PER_BLOCK>>>
    (
        nFaces,
        owner.cdata(),
        neighbour.cdata(),
        upper.cdata(),
        lower.cdata(),
        diag.data()
    );
    CHECK_LAST_CUDA_ERROR();
}

void Foam::cudalduMatrixExecutor::computeSumMagOffDiag
(
    const devicelduMatrix& matrix,
    deviceField<scalar>& sumOff
) const
{
    const label nFaces = matrix.mesh().nInternalFaces();
    const deviceField<label>& owner = matrix.mesh().owner();
    const deviceField<label>& neighbour = matrix.mesh().neighbour();
    const deviceField<scalar>& upper = matrix.upper();
    const deviceField<scalar>& lower = matrix.lower();
    const int numBlocks = SET_NUM_BLOCKS(nFaces);
    cudaComputeSumMagOffDiag<<<numBlocks, NUM_THREADS_PER_BLOCK>>>
    (
        nFaces,
        owner.cdata(),
        neighbour.cdata(),
        upper.cdata(),
        lower.cdata(),
        sumOff.data()
    );
    CHECK_LAST_CUDA_ERROR();
}

void Foam::cudalduMatrixExecutor::computeSumAInterfaces
(
    const devicelduMatrix& matrix,
    const label patchi,
    const deviceField<scalar>& pCoeffs,
    deviceField<scalar>& sumA
) const
{
    const label beginFace = matrix.mesh().boundaryMesh()[patchi].begin();
    const label patchSize = matrix.mesh().boundaryMesh()[patchi].size();
    const deviceField<label>& owner = matrix.mesh().owner();
    const int numBlocks = SET_NUM_BLOCKS(patchSize);
    cudaComputeSumAInterfaces<<<numBlocks, NUM_THREADS_PER_BLOCK>>>
    (
        beginFace,
        patchSize,
        owner.cdata(),
        pCoeffs.cdata(),
        sumA.data()
    );
    CHECK_LAST_CUDA_ERROR();
    return;
}

void Foam::cudalduMatrixExecutor::computeAmulDiag
(
    const devicelduMatrix& matrix,
    const deviceField<scalar>& psi,
    deviceField<scalar>& Apsi
) const
{
    const label nCells = matrix.mesh().nCells();
    const deviceField<scalar>& diag = matrix.diag();
    const int numBlocks = SET_NUM_BLOCKS(nCells);
    cudaComputeAmulDiag<<<numBlocks, NUM_THREADS_PER_BLOCK>>>
    (
        nCells,
        diag.cdata(),
        psi.cdata(),
        Apsi.data()
    );
    CHECK_LAST_CUDA_ERROR();
    return;
}

void Foam::cudalduMatrixExecutor::computeAmulOffDiag
(
    const devicelduMatrix& matrix,
    const deviceField<scalar>& psi,
    deviceField<scalar>& Apsi
) const
{
    const label nFaces = matrix.mesh().nInternalFaces();
    const deviceField<label>& owner = matrix.mesh().owner();
    const deviceField<label>& neighbour = matrix.mesh().neighbour();
    const deviceField<scalar>& upper = matrix.upper();
    const deviceField<scalar>& lower = matrix.lower();
    const int numBlocks = SET_NUM_BLOCKS(nFaces);
    cudaComputeAmulOffDiag<<<numBlocks, NUM_THREADS_PER_BLOCK>>>
    (
        nFaces,
        owner.cdata(),
        neighbour.cdata(),
        upper.cdata(),
        lower.cdata(),
        psi.cdata(),
        Apsi.data()
    );
    CHECK_LAST_CUDA_ERROR();
    return;
}

void Foam::cudalduMatrixExecutor::computeTmulOffDiag
(
    const devicelduMatrix& matrix,
    const deviceField<scalar>& psi,
    deviceField<scalar>& Apsi
) const
{
    const label nFaces = matrix.mesh().nInternalFaces();
    const deviceField<label>& owner = matrix.mesh().owner();
    const deviceField<label>& neighbour = matrix.mesh().neighbour();
    const deviceField<scalar>& upper = matrix.upper();
    const deviceField<scalar>& lower = matrix.lower();
    const int numBlocks = SET_NUM_BLOCKS(nFaces);
    cudaComputeAmulOffDiag<<<numBlocks, NUM_THREADS_PER_BLOCK>>>
    (
        nFaces,
        owner.cdata(),
        neighbour.cdata(),
        lower.cdata(),
        upper.cdata(),
        psi.cdata(),
        Apsi.data()
    );
    CHECK_LAST_CUDA_ERROR();
    return;
}

void Foam::cudalduMatrixExecutor::computeNormFactor
(
    const label size,
    const deviceField<scalar>& Apsi,
    const deviceField<scalar>& tmpField,
    const deviceField<scalar>& source,
    deviceField<scalar>& temp
) const
{
    int numBlocks = SET_NUM_BLOCKS_MULTI(size, 2);
    cudaComputeNormFactor<<<numBlocks, NUM_THREADS_PER_BLOCK>>> // |Apsi - tmpField| - |source - tmpField|
    (
        size,
        Apsi.cdata(),
        tmpField.cdata(),
        source.cdata(),
        temp.data()
    );
    CHECK_LAST_CUDA_ERROR();
    return;
}

template<class Type>
void Foam::cudalduMatrixExecutor::computeH
(
    const devicelduMatrix& matrix,
    const deviceField<Type>& psi,
    deviceField<Type>& Hpsi
) const
{
    const label nInternalFaces = matrix.mesh().nInternalFaces();
    const deviceField<label>& u = matrix.mesh().neighbour();
    const deviceField<label>& l = matrix.mesh().owner();
    const deviceField<scalar>& lower = matrix.lower();
    const deviceField<scalar>& upper = matrix.upper();
    const label nComps = pTraits<Type>::nComponents;
    const int numBlocks = SET_NUM_BLOCKS(nInternalFaces);
    cudaComputeH<nComps><<<numBlocks, NUM_THREADS_PER_BLOCK>>>
    (
        nInternalFaces,
        u.cdata(),
        l.cdata(),
        lower.cdata(),
        upper.cdata(),
        reinterpret_cast<const double*>(psi.cdata()),
        reinterpret_cast<double*>(Hpsi.data())
    );
    return;
}

void Foam::cudalduMatrixExecutor::computeH1
(
    const devicelduMatrix& matrix,
    deviceField<scalar>& H1
) const
{
    const label nInternalFaces = matrix.mesh().nInternalFaces();
    const deviceField<label>& u = matrix.mesh().neighbour();
    const deviceField<label>& l = matrix.mesh().owner();
    const deviceField<scalar>& lower = matrix.lower();
    const deviceField<scalar>& upper = matrix.upper();
    const int numBlocks = SET_NUM_BLOCKS(nInternalFaces);
    cudaComputeH1<<<numBlocks, NUM_THREADS_PER_BLOCK>>>
    (
        nInternalFaces,
        u.cdata(),
        l.cdata(),
        lower.cdata(),
        upper.cdata(),
        H1.data()
    );
    return;
}

template<class Type>
void Foam::cudalduMatrixExecutor::computeFaceH
(
    const devicelduMatrix& matrix,
    const deviceField<Type>& psi,
    deviceField<Type>& faceHpsi
) const
{
    const label nInternalFaces = matrix.mesh().nInternalFaces();
    const deviceField<label>& u = matrix.mesh().neighbour();
    const deviceField<label>& l = matrix.mesh().owner();
    const deviceField<scalar>& lower = matrix.lower();
    const deviceField<scalar>& upper = matrix.upper();
    const label nComps = pTraits<Type>::nComponents;
    const int numBlocks = SET_NUM_BLOCKS(nInternalFaces);
    cudaComputeFaceH<nComps><<<numBlocks, NUM_THREADS_PER_BLOCK>>>
    (
        nInternalFaces,
        u.cdata(),
        l.cdata(),
        lower.cdata(),
        upper.cdata(),
        reinterpret_cast<const double*>(psi.cdata()),
        reinterpret_cast<double*>(faceHpsi.data())
    );
    return;
}

// * * * * * * * * * * * * * Explicit instantiations  * * * * * * * * * * * //

#define makecpulduMatrixExecutor(Type)                                  \
    template void Foam::cudalduMatrixExecutor::computeH<Foam::Type>     \
    (                                                                   \
        const devicelduMatrix& matrix,                                  \
        const deviceField<Type>& psi,                                   \
        deviceField<Type>& Hpsi                                         \
    ) const;                                                            \
    template void Foam::cudalduMatrixExecutor::computeFaceH<Foam::Type> \
    (                                                                   \
        const devicelduMatrix& matrix,                                  \
        const deviceField<Type>& psi,                                   \
        deviceField<Type>& faceHpsi                                     \
    ) const;

makecpulduMatrixExecutor(scalar)
makecpulduMatrixExecutor(vector)

// ************************************************************************* //


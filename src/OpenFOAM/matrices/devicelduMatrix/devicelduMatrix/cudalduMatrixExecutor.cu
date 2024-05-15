/*---------------------------------------------------------------------------*\
  =========                 |
  \\      /  F ield         | OpenFOAM: The Open Source CFD Toolbox
   \\    /   O peration     |
    \\  /    A nd           | www.openfoam.com
     \\/     M anipulation  |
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

#include "cudalduMatrixExecutor.H"
#include "devicelduMatrix.H"
#include "kernels.H"
#include "global.cuh"

// * * * * * * * * * * * * * * * * CUDA Kernels  * * * * * * * * * * * * * * //

__global__
void cudaComputeSumADiag
(
    const int nCells,
    const double * const diag,
    double * const sumA
)
{
    int celli = blockIdx.x * blockDim.x + threadIdx.x;
    if (celli < nCells)
    {
        sumA[celli] = diag[celli];
    }
}

__global__
void cudaComputeSumAOffDiag
(
    const int nInternalFaces,
    const int * const owner,
    const int * const neighbour,
    const double * const upper,
    const double * const lower,
    double * const sumA
)
{
    int facei = blockIdx.x * blockDim.x + threadIdx.x;
    if (facei < nInternalFaces)
    {
        int own = owner[facei];
        int nei = neighbour[facei];
        atomicAdd(&sumA[own], upper[facei]);
        atomicAdd(&sumA[nei], lower[facei]);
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
    int facei = blockIdx.x * blockDim.x + threadIdx.x;
    if (facei < patchSize)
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
    int celli = blockIdx.x * blockDim.x + threadIdx.x;
    if (celli < nCells)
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
    int facei = blockIdx.x * blockDim.x + threadIdx.x;
    if (facei < nInternalFaces)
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
    __shared__ double temp[NUM_THREADS_PER_BLOCK];
    int celli    = blockIdx.x * blockDim.x + threadIdx.x;
    int celliLoc = threadIdx.x;
    temp[celliLoc] = 0.0;
    if (celli < size)
    {
        temp[celliLoc] =  std::abs(Apsi[celli]   - avgPsiSumA[celli]) +
                          std::abs(source[celli] - avgPsiSumA[celli]);

        __syncthreads();

        if (celliLoc == 0)
        {
            double sum = 0;
            for (int iThread = 0; iThread < NUM_THREADS_PER_BLOCK; ++iThread)
            {
                sum += temp[iThread];
            }
            atomicAdd(normFactor, sum);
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
    int facei = blockIdx.x * blockDim.x + threadIdx.x;
    if (facei < nInternalFaces)
    {
        for (int cmpt = 0; cmpt < nComps; ++cmpt)
        {
            atomicAdd(&HpsiPtr[cmpt + nComps*uPtr[facei]], -lowerPtr[facei]*psiPtr[cmpt + nComps*lPtr[facei]]);
            atomicAdd(&HpsiPtr[cmpt + nComps*lPtr[facei]], -upperPtr[facei]*psiPtr[cmpt + nComps*uPtr[facei]]);
        }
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
    int facei = blockIdx.x * blockDim.x + threadIdx.x;
    if (facei < nInternalFaces)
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

void Foam::cudalduMatrixExecutor::computeSumADiag
(
    const devicelduMatrix& matrix,
    deviceField<scalar>& sumA
) const
{
    const label nCells = matrix.mesh().nCells();
    const deviceField<scalar>& diag = matrix.diag();
    int numBlocks = (nCells + NUM_THREADS_PER_BLOCK - 1) / NUM_THREADS_PER_BLOCK;
    cudaComputeSumADiag<<<numBlocks, NUM_THREADS_PER_BLOCK>>>
    (
        nCells,
        diag.cdata(),
        sumA.data()
    );
    CHECK_LAST_CUDA_ERROR();
    return;
}

void Foam::cudalduMatrixExecutor::computeSumAOffDiag
(
    const devicelduMatrix& matrix,
    deviceField<scalar>& sumA
) const
{
    const label nFaces = matrix.mesh().nInternalFaces();
    const deviceField<label>& owner = matrix.mesh().owner();
    const deviceField<label>& neighbour = matrix.mesh().neighbour();
    const deviceField<scalar>& upper = matrix.upper();
    const deviceField<scalar>& lower = matrix.lower();
    int numBlocks = (nFaces + NUM_THREADS_PER_BLOCK - 1) / NUM_THREADS_PER_BLOCK;
    cudaComputeSumAOffDiag<<<numBlocks, NUM_THREADS_PER_BLOCK>>>
    (
        nFaces,
        owner.cdata(),
        neighbour.cdata(),
        upper.cdata(),
        lower.cdata(),
        sumA.data()
    );
    CHECK_LAST_CUDA_ERROR();
    return;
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
    int numBlocks = (patchSize + NUM_THREADS_PER_BLOCK - 1) / NUM_THREADS_PER_BLOCK;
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
    int numBlocks = (nCells + NUM_THREADS_PER_BLOCK - 1) / NUM_THREADS_PER_BLOCK;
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
    int numBlocks = (nFaces + NUM_THREADS_PER_BLOCK - 1) / NUM_THREADS_PER_BLOCK;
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
    int numBlocks = (nFaces + NUM_THREADS_PER_BLOCK - 1) / NUM_THREADS_PER_BLOCK;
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
    int numBlocks = (size + NUM_THREADS_PER_BLOCK - 1) / NUM_THREADS_PER_BLOCK;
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
    const int numBlocks = (nInternalFaces + NUM_THREADS_PER_BLOCK - 1) / NUM_THREADS_PER_BLOCK;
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
    const int numBlocks = (nInternalFaces + NUM_THREADS_PER_BLOCK - 1) / NUM_THREADS_PER_BLOCK;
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


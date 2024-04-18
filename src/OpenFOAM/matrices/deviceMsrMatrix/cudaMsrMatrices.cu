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

// ************************************************************************* //

#include "deviceMsrMatrix.C"
#include "deviceField.H"
#include "kernels.H"
#include "global.cuh"
#include <cub/cub.cuh>

// * * * * * * * * * * * * * * * * CUDA Kernels  * * * * * * * * * * * * * * //

__global__
void cudaMsrInitializeSequence
(
    const int   totNnz,
          int * tmpPerm
)
{
    int iNnz = blockIdx.x * blockDim.x + threadIdx.x;

    // Initialize tmpPerm = [0, 1, ... totNnz-1]
    if(iNnz < totNnz)
    {
        tmpPerm[iNnz] = iNnz;
    }
}

__global__
void cudaMsrInitializeAddr
(
    const int   nInternalFaces,
    const int * const owner,
    const int * const neighbour,
          int * rowIndTmp,
          int * colIndTmp
)
{
    int iNnz = blockIdx.x * blockDim.x + threadIdx.x;

    if(iNnz < nInternalFaces)
    {
        rowIndTmp[iNnz] = owner[iNnz];
        colIndTmp[iNnz] = neighbour[iNnz];

        rowIndTmp[nInternalFaces + iNnz] = neighbour[iNnz];
        colIndTmp[nInternalFaces + iNnz] = owner[iNnz];
    }
}


__global__
void cudaMsrInitializeAddrExt
(
    const int   nInternalFaces,
    const int   nnzExt,
    const int * const extRows,
    const int * const extCols,
          int * rowIndTmp,
          int * colIndTmp
)
{
    int iNnz = blockIdx.x * blockDim.x + threadIdx.x;

    if(iNnz < nnzExt)
    {
        rowIndTmp[2*nInternalFaces + iNnz] = extRows[iNnz];
        colIndTmp[2*nInternalFaces + iNnz] = extCols[iNnz];
    }
}


__global__
void cudaMsrLocToGlobON
(
    const int   nIntFaces,
    const int   lowOffGlobal,
    const int   uppOffGlobal,
          int * colIndicesGlobal
)
{
    int iNnz = blockIdx.x * blockDim.x + threadIdx.x;

    if(iNnz < nIntFaces)
    {
        colIndicesGlobal[iNnz] += uppOffGlobal;
        colIndicesGlobal[nIntFaces + iNnz] += lowOffGlobal;
    }
}


__global__
void cudaMsrComputeNNZ
(
    const int   totNnz,
    const int * const rowInd,
          int * nnz
)
{
    int iNnz = blockIdx.x * blockDim.x + threadIdx.x;

    if(iNnz<totNnz)
    {
        atomicAdd(&nnz[rowInd[iNnz]], 1);
    }
}

template<typename T>
__global__
void cudaMsrApplyPermutation
(
    const int   length,
    const int * const permArray,
    const T   * const srcArray,
          T   *       dstArray
)
{
    int i = blockIdx.x * blockDim.x + threadIdx.x;

    if(i < length)
    {
        dstArray[i] = srcArray[permArray[i]];
    }
}

__global__
void cudaMsrInitializeValueD
(
    const int   nCells,
    const double * const diag,
          double * valuesTmp
)
{
    int i = blockIdx.x * blockDim.x + threadIdx.x;

    if(i < nCells)
    {
        valuesTmp[i] = diag[i];
    }
}

__global__
void cudaMsrInitializeValueUL
(
    const int   nIntFaces,
    const double * const upper,
    const double * const lower,
          double * valuesTmp
)
{
    int i = blockIdx.x * blockDim.x + threadIdx.x;

    if(i < nIntFaces)
    {
        valuesTmp[i] = upper[i];
        valuesTmp[nIntFaces + i] = lower[i];
    }
}

__global__
void cudaMsrInitializeValueExt
(
    const int   nIntFaces,
    const int   nnzExt,
    const double * const extValues,
          double * valuesTmp
)
{
    int i = blockIdx.x * blockDim.x + threadIdx.x;

    if(i < nnzExt)
    {
        valuesTmp[2*nIntFaces + i] = extValues[i];
    }
}


// * * * * * * * * * * * * * *  Wrapper functions * * * * * * * * * * * * * * //

inline void initializeAddressing
(
    const int   nInternalFaces,
    const int   totNnz,
    const int * const owner,
    const int * const neighbour,
          int * tmpPerm,
          int * rowIndTmp,
          int * colIndTmp
)
{
    // Initialize tmpPerm = [0, 1, ... totNnz-1]
    int numBlocks = (totNnz + NUM_THREADS_PER_BLOCK - 1) / NUM_THREADS_PER_BLOCK;
    cudaMsrInitializeSequence<<<numBlocks, NUM_THREADS_PER_BLOCK>>>
    (
        totNnz,
        tmpPerm
    );

    // Initialize: rowindicesTmp = [(owner), (neighbour)]
    //             colindicesTmp = [(neighbour), (owner)]
    numBlocks = (nInternalFaces + NUM_THREADS_PER_BLOCK - 1) / NUM_THREADS_PER_BLOCK;
    cudaMsrInitializeAddr<<<numBlocks, NUM_THREADS_PER_BLOCK>>>
    (
        nInternalFaces,
        owner,
        neighbour,
        rowIndTmp,
        colIndTmp
    );

    cudaDeviceSynchronize();

    CHECK_LAST_CUDA_ERROR();
    return;
}


inline void initializeAddressingExt
(
    const int   nInternalFaces,
    const int   nnzExt,
    const int   totNnz,
    const int * const owner,
    const int * const neighbour,
    const int * const extRows,
    const int * const extCols,
          int * tmpPerm,
          int * rowIndTmp,
          int * colIndTmp
)
{
    // Initialize tmpPerm = [0, 1, ... totNnz-1]
    // Initialize: rowindicesTmp = [(owner), (neighbour), (extrows)]
    //             colindicesTmp = [(neighbour), (owner), (extcols)]
    initializeAddressing
    (
        nInternalFaces,
        totNnz,
        owner,
        neighbour,
        tmpPerm,
        rowIndTmp,
        colIndTmp
    );

    int numBlocks = (nnzExt + NUM_THREADS_PER_BLOCK - 1) / NUM_THREADS_PER_BLOCK;
    cudaMsrInitializeAddrExt<<<numBlocks, NUM_THREADS_PER_BLOCK>>>
    (
        nInternalFaces,
        nnzExt,
        extRows,
        extCols,
        rowIndTmp,
        colIndTmp
    );

    cudaDeviceSynchronize();

    CHECK_LAST_CUDA_ERROR();
    return;
}


inline void computeSorting
(
    const int   totNnz,
          int * tmpPerm,
          int * rowIndTmp,
          int * rowInd,
          int * ldu2msr
)
{
    cub::DoubleBuffer<int> d_keys(rowIndTmp, rowInd);
    cub::DoubleBuffer<int> d_values(tmpPerm, ldu2msr);

    // Determine temporary device storage requirements for sort pairs
    void * tempStorage = NULL;
    size_t tempStorageBytes = 0;
    cub::DeviceRadixSort::SortPairs(tempStorage, tempStorageBytes, d_keys, d_values, totNnz);
    // Allocate temporary storage for exclusive sort pairs
    cudaMalloc(&tempStorage, tempStorageBytes);
    // Run radix sort pairs
    cub::DeviceRadixSort::SortPairs(tempStorage, tempStorageBytes, d_keys, d_values, totNnz);

    rowInd = d_keys.Current();
    ldu2msr = d_values.Current();

    cudaFree(tempStorage);

    CHECK_LAST_CUDA_ERROR();
    return;
}


inline void localToGlobalColIndices
(
    const int nIntFaces,
    const int lowOffGlobal,
    const int uppOffGlobal,
    int *colIndicesGlobal
)
{
    int numBlocks = (nIntFaces + NUM_THREADS_PER_BLOCK - 1) / NUM_THREADS_PER_BLOCK;
    cudaMsrLocToGlobON<<<numBlocks, NUM_THREADS_PER_BLOCK>>>
    (
        nIntFaces,
        lowOffGlobal,
        uppOffGlobal,
        colIndicesGlobal
    );

    cudaDeviceSynchronize();
    CHECK_LAST_CUDA_ERROR();

    return;
}


inline void applyAddressingPermutation
(
    const int   nCells,
    const int   totNnz,
    const int * const ldu2msr,
    const int * const colIndTmp,
    const int * const rowInd,
          int * colInd,
          int * ownStart
)
{
    Foam::deviceField<Foam::label> nnz(nCells + 1, Foam::Zero);

    int numBlocks = (totNnz + NUM_THREADS_PER_BLOCK - 1) / NUM_THREADS_PER_BLOCK;
    cudaMsrComputeNNZ<<<numBlocks, NUM_THREADS_PER_BLOCK>>>
    (
        totNnz,
        rowInd,
        nnz.data()
    );
    cudaDeviceSynchronize();

    // Determine temporary device storage requirements for exclusive prefix scan
    void     *d_temp_storage = NULL;
    size_t   temp_storage_bytes = 0;
    cub::DeviceScan::ExclusiveSum(d_temp_storage, temp_storage_bytes, nnz.data(), ownStart, nCells + 1);

    // Allocate temporary storage for exclusive prefix scan
    cudaMalloc(&d_temp_storage, temp_storage_bytes);

    // Run exclusive prefix min-scan
    cub::DeviceScan::ExclusiveSum(d_temp_storage, temp_storage_bytes, nnz.data(), ownStart, nCells + 1);

    cudaMsrApplyPermutation<int><<<numBlocks, NUM_THREADS_PER_BLOCK>>>
    (
        totNnz,
        ldu2msr,
        colIndTmp,
        colInd
    );

    cudaDeviceSynchronize();

    // cudaFree(nnz);
    cudaFree(d_temp_storage);

    CHECK_LAST_CUDA_ERROR();
    return;
}


inline void initializeValue
(
    const int   nIntFaces,
    const double * const upper,
    const double * const lower,
          double * valuesTmp
)
{
    // Initialize valuesTmp = [(upper), (lower)]

    int numBlocks = (nIntFaces + NUM_THREADS_PER_BLOCK - 1) / NUM_THREADS_PER_BLOCK;
    cudaMsrInitializeValueUL<<<numBlocks, NUM_THREADS_PER_BLOCK>>>
    (
        nIntFaces,
        upper,
        lower,
        valuesTmp
    );

    cudaDeviceSynchronize();

    CHECK_LAST_CUDA_ERROR();
    return;
}


inline void initializeValueExt
(
    const int   nIntFaces,
    const int   nnzExt,
    const double * const upper,
    const double * const lower,
    const double * const extValue,
          double * valuesTmp
)
{
    // Initialize valuesTmp = [(upper), (lower), (extValues)]
    initializeValue
    (
        nIntFaces,
        upper,
        lower,
        valuesTmp
    );

    int numBlocks = (nnzExt + NUM_THREADS_PER_BLOCK - 1) / NUM_THREADS_PER_BLOCK;
    cudaMsrInitializeValueExt<<<numBlocks, NUM_THREADS_PER_BLOCK>>>
    (
        nIntFaces,
        nnzExt,
        extValue,
        valuesTmp
    );

    cudaDeviceSynchronize();

    CHECK_LAST_CUDA_ERROR();
    return;
}


inline void applyValuePermutation
(
    const int   totNnz,
    const int * const ldu2msr,
    const double * const valuesTmp,
          double * values
)
{
    int numBlocks = (totNnz + NUM_THREADS_PER_BLOCK - 1) / NUM_THREADS_PER_BLOCK;
    cudaMsrApplyPermutation<double><<<numBlocks, NUM_THREADS_PER_BLOCK>>>
    (
        totNnz,
        ldu2msr,
        valuesTmp,
        values
    );

    cudaDeviceSynchronize();

    CHECK_LAST_CUDA_ERROR();
    return;
}

// * * * * * * * * * * * *  Public Member Functions * * * * * * * * * * * *  //

//- Find permutation array and new addressing vectors (no interface)
void Foam::deviceMsrMatrix::computePermutation(const devicelduMatrix& lduMatrix)
{
    const label nCells = lduMatrix.mesh().nCells();
    const label nIntFaces = lduMatrix.mesh().nInternalFaces();
    const label offNnz = 2*nIntFaces;

    const deviceField<Foam::label>& own = lduMatrix.mesh().owner();
    const deviceField<Foam::label>& neigh = lduMatrix.mesh().neighbour();

    ownerStartPtr_ = new deviceField<Foam::label>(nCells+1, Foam::Zero);
    ldu2msrPerm_ = new deviceField<Foam::label>(offNnz);
    colIndicesPtr_ = new deviceField<Foam::label>(offNnz);

    deviceField<Foam::label> rowIndices(offNnz);
    deviceField<Foam::label> tmpPerm(offNnz);
    deviceField<Foam::label> rowindicesTmp(offNnz);
    deviceField<Foam::label> colindicesTmp(offNnz);

    // Initialize: tmpPerm = [0, 1, ... offNnz-1]
    //             rowindicesTmp = [(owner), (neighbour)]
    //             colindicesTmp = [(neighbour), (owner)]
    initializeAddressing
    (
        nIntFaces,
        offNnz,
        own.cdata(),
        neigh.cdata(),
        tmpPerm.data(),
        rowindicesTmp.data(),
        colindicesTmp.data()
    );

    // Compute sorting to obtain permutation
    computeSorting
    (
        offNnz,
        tmpPerm.data(),
        rowindicesTmp.data(),
        rowIndices.data(),
        ldu2msrPerm_->data()
    );

    // Apply permutation vector to find colIndices + compute ownerStart
    applyAddressingPermutation
    (
        nCells,
        offNnz,
        ldu2msrPerm_->cdata(),
        colindicesTmp.cdata(),
        rowIndices.cdata(),
        colIndicesPtr_->data(),
        ownerStartPtr_->data()
    );
}

//- Find permutation array and new addressing vectors
void Foam::deviceMsrMatrix::computePermutation
(
    const devicelduMatrix& lduMatrix,
    const label lowOffGlobal,
    const label uppOffGlobal,
    const deviceField<label>& extRows,
    const deviceField<label>& extCols
)
{
    const label nCells = lduMatrix.mesh().nCells();
    const label nIntFaces = lduMatrix.mesh().nInternalFaces();
    const label nnzExt = extRows.size();
    const label offNnz = 2*nIntFaces + nnzExt;

    const deviceField<Foam::label>& own = lduMatrix.mesh().owner();
    const deviceField<Foam::label>& neigh = lduMatrix.mesh().neighbour();

    ownerStartPtr_ = new deviceField<Foam::label>(nCells+1, Foam::Zero);
    ldu2msrPerm_ = new deviceField<Foam::label>(offNnz);
    colIndicesPtr_ = new deviceField<Foam::label>(offNnz);

    deviceField<Foam::label> rowIndices(offNnz);
    deviceField<Foam::label> tmpPerm(offNnz);
    deviceField<Foam::label> rowindicesTmp(offNnz);
    deviceField<Foam::label> colindicesTmp(offNnz);

    // Initialize: tmpPerm = [0, 1, ... offNnz-1]
    //             rowindicesTmp = [(owner), (neighbour), (extrows)]
    //             colindicesTmp = [(neighbour), (owner), (extcols)]
    initializeAddressingExt
    (
        nIntFaces,
        nnzExt,
        offNnz,
        own.cdata(),
        neigh.cdata(),
        extRows.cdata(),
        extCols.cdata(),
        tmpPerm.data(),
        rowindicesTmp.data(),
        colindicesTmp.data()
    );

    // Compute sorting to obtain permutation
    computeSorting
    (
        offNnz,
        tmpPerm.data(),
        rowindicesTmp.data(),
        rowIndices.data(),
        ldu2msrPerm_->data()
    );

    // Make column indices from local to global
    localToGlobalColIndices
    (
        nIntFaces,
        lowOffGlobal,
        uppOffGlobal,
        colindicesTmp.data()
    );

    // Apply permutation vector to find colIndices + compute ownerStart
    applyAddressingPermutation
    (
        nCells,
        offNnz,
        ldu2msrPerm_->cdata(),
        colindicesTmp.cdata(),
        rowIndices.cdata(),
        colIndicesPtr_->data(),
        ownerStartPtr_->data()
    );
}

//- Apply permutation to LDU values (no permutation)
void Foam::deviceMsrMatrix::applyPermutation(const devicelduMatrix& lduMatrix)
{
    // Verify that the permutation has already been computed
    if(!ldu2msrPerm_)
    {
        computePermutation(lduMatrix);
    }

    label nIntFaces = lduMatrix.mesh().nInternalFaces();
    label nCells = lduMatrix.mesh().nCells();
    label offNnz = 2*nIntFaces;

    const deviceField<Foam::scalar>& diag = lduMatrix.diag();
    const deviceField<Foam::scalar>& upper = lduMatrix.upper();
    const deviceField<Foam::scalar>& lower = lduMatrix.lower();

    if(!offDiagValuesPtr_)
    {
        offDiagValuesPtr_ = new deviceField<Foam::scalar>(offNnz);
    }

    // Initialize valuesTmp = [(diag), (upper), (lower)]
    deviceField<Foam::scalar> valuesTmp(offNnz);

    initializeValue
    (
        nIntFaces,
        upper.cdata(),
        lower.cdata(),
        valuesTmp.data()
    );

    // Apply permutation
    applyValuePermutation
    (
        offNnz,
        ldu2msrPerm_->cdata(),
        valuesTmp.cdata(),
        offDiagValuesPtr_->data()
    );
}

//- Apply permutation from LDU to CSR considering the interface values
void Foam::deviceMsrMatrix:: applyPermutation
(
    const devicelduMatrix& lduMatrix,
    const label diagIndexGlobal,
    const label lowOffGlobal,
    const label uppOffGlobal,
    const deviceField<label>& extRows,
    const deviceField<label>& extCols,
    const deviceField<scalar>& extVals
)
{
    // Verify that the permutation has already been computed
    if(!ldu2msrPerm_)
    {
        computePermutation(
            lduMatrix,
            lowOffGlobal,
            uppOffGlobal,
            extRows,
            extCols
        );
    }

    label nIntFaces = lduMatrix.mesh().nInternalFaces();
    label nnzExt = extVals.size();
    label offNnz = 2*nIntFaces + nnzExt;

    const deviceField<Foam::scalar>& upper = lduMatrix.upper();
    const deviceField<Foam::scalar>& lower = lduMatrix.lower();

    if(!offDiagValuesPtr_)
    {
        offDiagValuesPtr_ = new deviceField<Foam::scalar>(offNnz);
    }

    // Initialize valuesTmp = [(upper), (lower), (extValues)]
    deviceField<Foam::scalar> valuesTmp(offNnz);

    initializeValueExt
    (
        nIntFaces,
        nnzExt,
        upper.cdata(),
        lower.cdata(),
        extVals.cdata(),
        valuesTmp.data()
    );

    // Apply permutation
    applyValuePermutation
    (
        offNnz,
        ldu2msrPerm_->cdata(),
        valuesTmp.cdata(),
        offDiagValuesPtr_->data()
    );
}

//- Apply permutation from LDU to CSR considering the interface values
void Foam::deviceMsrMatrix:: applyPermutation
(
    const devicelduMatrix& lduMatrix,
    const deviceField<scalar>& extVals
)
{
    label nIntFaces = lduMatrix.mesh().nInternalFaces();
    label nnzExt = extVals.size();
    label offNnz = 2*nIntFaces + nnzExt;

    const deviceField<Foam::scalar>& upper = lduMatrix.upper();
    const deviceField<Foam::scalar>& lower = lduMatrix.lower();

    if(!offDiagValuesPtr_)
    {
        offDiagValuesPtr_ = new deviceField<Foam::scalar>(offNnz);
    }

    // Initialize valuesTmp = [(upper), (lower), (extValues)]
    deviceField<Foam::scalar> valuesTmp(offNnz);

    initializeValueExt
    (
        nIntFaces,
        nnzExt,
        upper.cdata(),
        lower.cdata(),
        extVals.cdata(),
        valuesTmp.data()
    );

    // Apply permutation
    applyValuePermutation
    (
        offNnz,
        ldu2msrPerm_->cdata(),
        valuesTmp.cdata(),
        offDiagValuesPtr_->data()
    );
}

// * * * * * * * * * * * * * Explicit instantiations  * * * * * * * * * * *  //

// ************************************************************************* //

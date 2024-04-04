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

#include "deviceCsrMatrix.C"
#include "deviceField.H"
#include "kernels.H"
#include "global.cuh"
#include <cub/cub.cuh>

// * * * * * * * * * * * * * * * * CUDA Kernels  * * * * * * * * * * * * * * //

__global__
void cudaInitializeSequence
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
void cudaInitializeSequencePair
(
    const int   nnz,
          int * rowInd,
          int * colInd
)
{
    int iNnz = blockIdx.x * blockDim.x + threadIdx.x;

    if(iNnz < nnz)
    {
        rowInd[iNnz] = iNnz;
        colInd[iNnz] = iNnz;
    }
}

__global__
void cudaInitializeAddr
(
    const int   nCells,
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
        rowIndTmp[nCells + iNnz] = owner[iNnz];
        colIndTmp[nCells + iNnz] = neighbour[iNnz];

        rowIndTmp[nCells + nInternalFaces + iNnz] = neighbour[iNnz];
        colIndTmp[nCells + nInternalFaces + iNnz] = owner[iNnz];
    }
}


__global__
void cudaInitializeAddrExt
(
    const int   nCells,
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
        rowIndTmp[nCells + 2*nInternalFaces + iNnz] = extRows[iNnz];
        colIndTmp[nCells + 2*nInternalFaces + iNnz] = extCols[iNnz];
    }
}


__global__ 
void cudaLocToGlobD
(
    const int   nRows,
    const int   diagIndexGlobal,
          int * colIndicesGlobal
)
{
    int iNnz = blockIdx.x * blockDim.x + threadIdx.x;

    if(iNnz < nRows)
    {
        colIndicesGlobal[iNnz] += diagIndexGlobal;
    }
}


__global__ 
void cudaLocToGlobON
(
    const int   nRows,
    const int   nIntFaces,
    const int   lowOffGlobal,
    const int   uppOffGlobal,
          int * colIndicesGlobal
)
{
    int iNnz = blockIdx.x * blockDim.x + threadIdx.x;

    if(iNnz < nIntFaces)
    {
        colIndicesGlobal[nRows + iNnz] += uppOffGlobal;
        colIndicesGlobal[nRows + nIntFaces + iNnz] += lowOffGlobal;
    }
}


__global__
void cudaComputeNNZ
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
void cudaApplyPermutation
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
void cudaInitializeValueD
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
void cudaInitializeValueUL
(
    const int   nCells,
    const int   nIntFaces,
    const double * const upper,
    const double * const lower,
          double * valuesTmp
)
{
    int i = blockIdx.x * blockDim.x + threadIdx.x;

    if(i < nIntFaces)
    {
        valuesTmp[nCells + i] = upper[i];
        valuesTmp[nCells + nIntFaces + i] = lower[i];
    }
}

__global__
void cudaInitializeValueExt
(
    const int   nCells,
    const int   nIntFaces,
    const int   nnzExt,
    const double * const extValues,
          double * valuesTmp
)
{
    int i = blockIdx.x * blockDim.x + threadIdx.x;

    if(i < nnzExt)
    {
        valuesTmp[nCells + 2*nIntFaces + i] = extValues[i];
    }
}


// * * * * * * * * * * * * * *  Wrapper functions * * * * * * * * * * * * * * //

inline void initializeAddressing
(
    const int   nCells,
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
    cudaInitializeSequence<<<numBlocks, NUM_THREADS_PER_BLOCK>>>
    (
        totNnz,
        tmpPerm
    );

    // Initialize: rowindicesTmp = [0, ... nCells-1, (owner), (neighbour)]
    //             colindicesTmp = [0, ... nCells-1, (neighbour), (owner)]
    numBlocks = nCells / NUM_THREADS_PER_BLOCK + 1;
    cudaInitializeSequencePair<<<numBlocks, NUM_THREADS_PER_BLOCK>>>
    (
        nCells,
        rowIndTmp,
        colIndTmp
    );

    numBlocks = (nInternalFaces + NUM_THREADS_PER_BLOCK - 1) / NUM_THREADS_PER_BLOCK;
    cudaInitializeAddr<<<numBlocks, NUM_THREADS_PER_BLOCK>>>
    (
        nCells,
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
    const int   nCells,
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
    // Initialize: rowindicesTmp = [0, ... nCells-1, (owner), (neighbour), (extrows)]
    //             colindicesTmp = [0, ... nCells-1, (neighbour), (owner), (extcols)]
    initializeAddressing
    (
        nCells,
        nInternalFaces,
        totNnz,
        owner,
        neighbour,
        tmpPerm,
        rowIndTmp,
        colIndTmp
    );

    int numBlocks = (nnzExt + NUM_THREADS_PER_BLOCK - 1) / NUM_THREADS_PER_BLOCK;
    cudaInitializeAddrExt<<<numBlocks, NUM_THREADS_PER_BLOCK>>>
    (
        nCells,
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
          int * ldu2csr
)
{
    cub::DoubleBuffer<int> d_keys(rowIndTmp, rowInd);
    cub::DoubleBuffer<int> d_values(tmpPerm, ldu2csr);

    // Determine temporary device storage requirements for sort pairs
    void * tempStorage = NULL;
    size_t tempStorageBytes = 0;
    cub::DeviceRadixSort::SortPairs(tempStorage, tempStorageBytes, d_keys, d_values, totNnz);
    // Allocate temporary storage for exclusive sort pairs
    cudaMalloc(&tempStorage, tempStorageBytes);
    // Run radix sort pairs
    cub::DeviceRadixSort::SortPairs(tempStorage, tempStorageBytes, d_keys, d_values, totNnz);

    rowInd = d_keys.Current();
    ldu2csr = d_values.Current();

    cudaFree(tempStorage);

    CHECK_LAST_CUDA_ERROR();
    return;
}


inline void localToGlobalColIndices
(
    const int nRows,
    const int nIntFaces,
    const int diagIndexGlobal,
    const int lowOffGlobal,
    const int uppOffGlobal,
    int *colIndicesGlobal
)
{
    int numBlocks = (nRows + NUM_THREADS_PER_BLOCK - 1) / NUM_THREADS_PER_BLOCK;
    cudaLocToGlobD<<<numBlocks, NUM_THREADS_PER_BLOCK>>>
    (
        nRows,
        diagIndexGlobal,
        colIndicesGlobal
    );

    numBlocks = (nRows + NUM_THREADS_PER_BLOCK - 1) / NUM_THREADS_PER_BLOCK;
    cudaLocToGlobON<<<numBlocks, NUM_THREADS_PER_BLOCK>>>
    (
        nRows,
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
    const int * const ldu2csr,
    const int * const colIndTmp,
    const int * const rowInd,
          int * colInd,
          int * ownStart
)
{
    Foam::deviceField<Foam::label> nnz(nCells + 1, Foam::Zero);
    // int * nnz;
    // cudaMalloc((void **)&nnz, (nCells + 1)*sizeof(int));
    // cudaMemset((void **)&nnz, 0, (nCells + 1)*sizeof(int));

    int numBlocks = (totNnz + NUM_THREADS_PER_BLOCK - 1) / NUM_THREADS_PER_BLOCK;
    cudaComputeNNZ<<<numBlocks, NUM_THREADS_PER_BLOCK>>>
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

    cudaApplyPermutation<int><<<numBlocks, NUM_THREADS_PER_BLOCK>>>
    (
        totNnz,
        ldu2csr,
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
    const int   nCells,
    const int   nIntFaces,
    const double * const diag,
    const double * const upper,
    const double * const lower,
          double * valuesTmp
)
{
    // Initialize valuesTmp = [(diag), (upper), (lower)]

    int numBlocks = (nCells + NUM_THREADS_PER_BLOCK - 1) / NUM_THREADS_PER_BLOCK;
    cudaInitializeValueD<<<numBlocks, NUM_THREADS_PER_BLOCK>>>
    (
        nCells,
        diag,
        valuesTmp
    );

    numBlocks = (nIntFaces + NUM_THREADS_PER_BLOCK - 1) / NUM_THREADS_PER_BLOCK;
    cudaInitializeValueUL<<<numBlocks, NUM_THREADS_PER_BLOCK>>>
    (
        nCells,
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
    const int   nCells,
    const int   nIntFaces,
    const int   nnzExt,
    const double * const diag,
    const double * const upper,
    const double * const lower,
    const double * const extValue,
          double * valuesTmp
)
{
    // Initialize valuesTmp = [(diag), (upper), (lower), (extValues)]
    initializeValue
    (
        nCells,
        nIntFaces,
        diag,
        upper,
        lower,
        valuesTmp
    );

    int numBlocks = (nnzExt + NUM_THREADS_PER_BLOCK - 1) / NUM_THREADS_PER_BLOCK;
    cudaInitializeValueExt<<<numBlocks, NUM_THREADS_PER_BLOCK>>>
    (
        nCells,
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
    const int * const ldu2csr,
    const double * const valuesTmp,
          double * values
)
{
    int numBlocks = (totNnz + NUM_THREADS_PER_BLOCK - 1) / NUM_THREADS_PER_BLOCK;
    cudaApplyPermutation<double><<<numBlocks, NUM_THREADS_PER_BLOCK>>>
    (
        totNnz,
        ldu2csr,
        valuesTmp,
        values
    );

    cudaDeviceSynchronize();

    CHECK_LAST_CUDA_ERROR();
    return;
}

// * * * * * * * * * * * *  Public Member Functions * * * * * * * * * * * *  //

//- Find permutation array and new addressing vectors (no interface)
template<template<class> class deviceField>
void Foam::deviceCsrMatrix<deviceField>::computePermutation(const devicelduMatrix<deviceField>& lduMatrix)
{
    const label nCells = lduMatrix.mesh().nCells();
    const label nIntFaces = lduMatrix.mesh().nInternalFaces();
    const label totNnz = nCells + 2*nIntFaces;

    const deviceField<Foam::label>& own = lduMatrix.mesh().owner();
    const deviceField<Foam::label>& neigh = lduMatrix.mesh().neighbour();

    ownerStartPtr_ = new deviceField<Foam::label>(nCells+1, Foam::Zero);
    ldu2csrPerm_ = new deviceField<Foam::label>(totNnz);
    colIndicesPtr_ = new deviceField<Foam::label>(totNnz);

    deviceField<Foam::label> rowIndices(totNnz);
    deviceField<Foam::label> tmpPerm(totNnz);
    deviceField<Foam::label> rowindicesTmp(totNnz);
    deviceField<Foam::label> colindicesTmp(totNnz);

    // Initialize: tmpPerm = [0, 1, ... totNnz-1]
    //             rowindicesTmp = [0, ... nCells-1, (owner), (neighbour)]
    //             colindicesTmp = [0, ... nCells-1, (neighbour), (owner)]
    initializeAddressing
    (
        nCells,
        nIntFaces,
        totNnz,
        own.cdata(),
        neigh.cdata(),
        tmpPerm.data(),
        rowindicesTmp.data(),
        colindicesTmp.data()
    );

    // Compute sorting to obtain permutation
    computeSorting
    (
        totNnz,
        tmpPerm.data(),
        rowindicesTmp.data(),
        rowIndices.data(),
        ldu2csrPerm_->data()
    );

    // Apply permutation vector to find colIndices + compute ownerStart
    applyAddressingPermutation
    (
        nCells,
        totNnz,
        ldu2csrPerm_->cdata(),
        colindicesTmp.cdata(),
        rowIndices.cdata(),
        colIndicesPtr_->data(),
        ownerStartPtr_->data()
    );
}

//- Find permutation array and new addressing vectors
template<template<class> class deviceField>
void Foam::deviceCsrMatrix<deviceField>::computePermutation
(
    const devicelduMatrix<deviceField>& lduMatrix,
    const label diagIndexGlobal,
    const label lowOffGlobal,
    const label uppOffGlobal,
    const deviceField<label>& extRows,
    const deviceField<label>& extCols
)
{
    const label nCells = lduMatrix.mesh().nCells();
    const label nIntFaces = lduMatrix.mesh().nInternalFaces();
    const label nnzExt = extRows.size();
    const label totNnz = nCells + 2*nIntFaces + nnzExt;

    const deviceField<Foam::label>& own = lduMatrix.mesh().owner();
    const deviceField<Foam::label>& neigh = lduMatrix.mesh().neighbour();

    ownerStartPtr_ = new deviceField<Foam::label>(nCells+1, Foam::Zero);
    ldu2csrPerm_ = new deviceField<Foam::label>(totNnz);
    colIndicesPtr_ = new deviceField<Foam::label>(totNnz);

    deviceField<Foam::label> rowIndices(totNnz);
    deviceField<Foam::label> tmpPerm(totNnz);
    deviceField<Foam::label> rowindicesTmp(totNnz);
    deviceField<Foam::label> colindicesTmp(totNnz);

    // Initialize: tmpPerm = [0, 1, ... totNnz-1]
    //             rowindicesTmp = [0, ... nCells-1, (owner), (neighbour), (extrows)]
    //             colindicesTmp = [0, ... nCells-1, (neighbour), (owner), (extcols)]
    initializeAddressingExt
    (
        nCells,
        nIntFaces,
        nnzExt,
        totNnz,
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
        totNnz,
        tmpPerm.data(),
        rowindicesTmp.data(),
        rowIndices.data(),
        ldu2csrPerm_->data()
    );

    // Make column indices from local to global
    localToGlobalColIndices
    (
        nCells,
        nIntFaces,
        diagIndexGlobal,
        lowOffGlobal,
        uppOffGlobal,
        colindicesTmp.data()
    );

    // Apply permutation vector to find colIndices + compute ownerStart
    applyAddressingPermutation
    (
        nCells,
        totNnz,
        ldu2csrPerm_->cdata(),
        colindicesTmp.cdata(),
        rowIndices.cdata(),
        colIndicesPtr_->data(),
        ownerStartPtr_->data()
    );
}

//- Apply permutation to LDU values (no permutation)
template<template<class> class deviceField>
void Foam::deviceCsrMatrix<deviceField>::applyPermutation(const devicelduMatrix<deviceField>& lduMatrix)
{
    // Verify that the permutation has already been computed
    if(!ldu2csrPerm_)
    {
        computePermutation(lduMatrix);
    }

    label nIntFaces = lduMatrix.mesh().nInternalFaces();
    label nCells = lduMatrix.mesh().nCells();
    label totNnz = nCells + 2*nIntFaces;

    const deviceField<Foam::scalar>& diag = lduMatrix.diag();
    const deviceField<Foam::scalar>& upper = lduMatrix.upper();
    const deviceField<Foam::scalar>& lower = lduMatrix.lower();

    if(!valuesPtr_)
    {
        valuesPtr_ = new deviceField<Foam::scalar>(totNnz);
    }

    // Initialize valuesTmp = [(diag), (upper), (lower)]
    deviceField<Foam::scalar> valuesTmp(totNnz);

    initializeValue
    (
        nCells,
        nIntFaces,
        diag.cdata(),
        upper.cdata(),
        lower.cdata(),
        valuesTmp.data()
    );

    // Apply permutation
    applyValuePermutation
    (
        totNnz,
        ldu2csrPerm_->cdata(),
        valuesTmp.cdata(),
        valuesPtr_->data()
    );
}

//- Apply permutation from LDU to CSR considering the interface values
template<template<class> class deviceField>
void Foam::deviceCsrMatrix<deviceField>:: applyPermutation
(
    const devicelduMatrix<deviceField>& lduMatrix,
    const label diagIndexGlobal,
    const label lowOffGlobal,
    const label uppOffGlobal,
    const deviceField<label>& extRows,
    const deviceField<label>& extCols,
    const deviceField<scalar>& extVals
)
{
    // Verify that the permutation has already been computed
    if(!ldu2csrPerm_)
    {
        computePermutation(
            lduMatrix,
            diagIndexGlobal,
            lowOffGlobal,
            uppOffGlobal,
            extRows,
            extCols
        );
    }

    label nIntFaces = lduMatrix.mesh().nInternalFaces();
    label nCells = lduMatrix.mesh().nCells();
    label nnzExt = extVals.size();
    label totNnz = nCells + 2*nIntFaces + nnzExt;

    const deviceField<Foam::scalar>& diag = lduMatrix.diag();
    const deviceField<Foam::scalar>& upper = lduMatrix.upper();
    const deviceField<Foam::scalar>& lower = lduMatrix.lower();

    valuesPtr_ = new deviceField<Foam::scalar>(totNnz);

    // Initialize valuesTmp = [(diag), (upper), (lower), (extValues)]
    deviceField<Foam::scalar> valuesTmp(totNnz);

    initializeValueExt
    (
        nCells,
        nIntFaces,
        nnzExt,
        diag.cdata(),
        upper.cdata(),
        lower.cdata(),
        extVals.cdata(),
        valuesTmp.data()
    );

    // Apply permutation
    applyValuePermutation
    (
        totNnz,
        ldu2csrPerm_->cdata(),
        valuesTmp.cdata(),
        valuesPtr_->data()
    );
}

//- Apply permutation from LDU to CSR considering the interface values
template<template<class> class deviceField>
void Foam::deviceCsrMatrix<deviceField>:: applyPermutation
(
    const devicelduMatrix<deviceField>& lduMatrix,
    const deviceField<scalar>& extVals
)
{
    label nIntFaces = lduMatrix.mesh().nInternalFaces();
    label nCells = lduMatrix.mesh().nCells();
    label nnzExt = extVals.size();
    label totNnz = nCells + 2*nIntFaces + nnzExt;

    const deviceField<Foam::scalar>& diag = lduMatrix.diag();
    const deviceField<Foam::scalar>& upper = lduMatrix.upper();
    const deviceField<Foam::scalar>& lower = lduMatrix.lower();

    valuesPtr_ = new deviceField<Foam::scalar>(totNnz);

    // Initialize valuesTmp = [(diag), (upper), (lower), (extValues)]
    deviceField<Foam::scalar> valuesTmp(totNnz);

    initializeValueExt
    (
        nCells,
        nIntFaces,
        nnzExt,
        diag.cdata(),
        upper.cdata(),
        lower.cdata(),
        extVals.cdata(),
        valuesTmp.data()
    );

    // Apply permutation
    applyValuePermutation
    (
        totNnz,
        ldu2csrPerm_->cdata(),
        valuesTmp.cdata(),
        valuesPtr_->data()
    );
}

// * * * * * * * * * * * * * Explicit instantiations  * * * * * * * * * * *  //

// ************************************************************************* //

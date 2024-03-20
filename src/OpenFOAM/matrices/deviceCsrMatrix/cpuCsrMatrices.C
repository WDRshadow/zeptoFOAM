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
#include <cmath>
#include <bits/stdc++.h>

// * * * * * * * * * * * * * * * * CPU Kernels  * * * * * * * * * * * * * * //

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
    for (int i = 0; i < totNnz; ++i)
    {
        tmpPerm[i] = i;
    }

    // Initialize: rowIndecesTmp = [0, ... totNnz-1, (owner), (neighbour)]
    //              colIndecesTmp = [0, ... totNnz-1, (neighbour), (owner)]
    //              valuesTmp = [(diag), (upper), (lower)]

    for(int i=0; i<nCells; ++i)
    {
        rowIndTmp[i] = i;
        colIndTmp[i] = i;
    }

    for(int i=0; i<nInternalFaces; ++i)
    {
        rowIndTmp[nCells + i] = owner[i];
        colIndTmp[nCells + i] = neighbour[i];

        rowIndTmp[nCells + nInternalFaces + i] = neighbour[i];
        colIndTmp[nCells + nInternalFaces + i] = owner[i];
    }

    return;
}

inline void computeSorting
(
    const int   totNnz,
    const int * const tmpPerm,
    const int * const rowIndTmp,
          int * rowInd,
          int * ldu2csr
)
{
    std::pair<int, int> *pairTmp = new std::pair<int, int>[totNnz];
    for(int i=0; i<totNnz; ++i)
    {
        pairTmp[i].first = rowIndTmp[i];
        pairTmp[i].second = tmpPerm[i];
    }
    std::vector< std::pair<int,int>> pairVect(pairTmp, pairTmp+totNnz);

    // Find the permutation vector
    std::sort(pairVect.begin(), pairVect.end());

    for(int i=0; i<totNnz; ++i)
    {
        rowInd[i] = pairVect[i].first;
        ldu2csr[i] = pairVect[i].second;
    }
}

inline void applyAddressingPermutation
(
    const int   nCells, //NOTE: it is not used but is need for the cuda kernel
    const int   totNnz,
    const int * const ldu2csr,
    const int * const colIndTmp,
    const int * const rowInd,
          int * colInd,
          int * ownStart
)
{
    int curRow = 0;

    for(int i=0; i<totNnz; ++i)
    {
        colInd[i] = colIndTmp[ldu2csr[i]];
        if(curRow < rowInd[i])
        {
            ownStart[rowInd[i]] = i;
        }
        curRow = rowInd[i];
    }

    ownStart[nCells] = totNnz;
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
    for(int i=0; i<nCells; ++i)
    {
        valuesTmp[i] = diag[i];
    }

    for(int i=0; i<nIntFaces; ++i)
    {
        valuesTmp[nCells + i] = upper[i];
        valuesTmp[nCells + nIntFaces + i] = lower[i];
    }
}

inline void applyValuePermutation
(
    const int   totNnz,
    const int * const ldu2csr,
    const double * const valuesTmp,
          double * values
)
{
    for(int i=0; i<totNnz; ++i)
    {
        values[i] = valuesTmp[ldu2csr[i]];
    }
}

// * * * * * * * * * * * *  Public Member Functions * * * * * * * * * * * *  //

//- Find permutation array and new addressing vectors
template<template<class> class deviceField>
void Foam::deviceCsrMatrix<deviceField>::computePermutation(const devicelduMatrix<deviceField>& lduMatrix)
{
    const label nCells = lduMatrix.mesh().nCells();
    const label nCellsPlusOne = nCells + 2;
    const label nIntFaces = lduMatrix.mesh().nInternalFaces();
    const label totNnz = nCells + 2*nIntFaces;

    const deviceField<Foam::label>& own = lduMatrix.mesh().owner();
    const deviceField<Foam::label>& neigh = lduMatrix.mesh().neighbour();

    ownerStartPtr_ = new deviceField<Foam::label>(nCells + 1, Foam::Zero);
    // cudaMalloc((void **)&ownerStartPtr_, (nCells + 1)*sizeof(int));
    // cudaMemset((void *)ownerStartPtr_, 0, (nCells + 1)*sizeof(int));
    ldu2csrPerm_ = new deviceField<Foam::label>(totNnz);
    colIndicesPtr_ = new deviceField<Foam::label>(totNnz);

    deviceField<Foam::label> rowIndices(totNnz);
    deviceField<Foam::label> tmpPerm(totNnz);
    deviceField<Foam::label> rowindicesTmp(totNnz);
    deviceField<Foam::label> colindicesTmp(totNnz);

    // Initialize: tmpPerm = [0, 1, ... totNnz-1]
    //             rowindicesTmp = [0, ... nCells-1, (owner), (neighbour)]
    //             colindicesTmp = [0, ... nCells-1, (neighbour), (owner)]
    //             valuesTmp = [(diag), (upper), (lower)]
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

//- Apply permutation to LDU values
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

// * * * * * * * * * * * * * Explicit instantiations  * * * * * * * * * * *  //

template class Foam::deviceCsrMatrix<Foam::cpuField>;

// ************************************************************************* //

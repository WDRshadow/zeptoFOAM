/*---------------------------------------------------------------------------*\
  =========                 |
  \\      /  F ield         | OpenFOAM: The Open Source CFD Toolbox
   \\    /   O peration     |
    \\  /    A nd           | www.openfoam.com
     \\/     M anipulation  |
-------------------------------------------------------------------------------
    Copyright (C) 2011-2017 OpenFOAM Foundation
    Copyright (C) 2019-2021 OpenCFD Ltd.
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

#include "deviceMsrMatrix.H"

// * * * * * * * * * * * * * * Static Data Members * * * * * * * * * * * * * //

/* namespace Foam
{
    defineTypeNameAndDebug(deviceMsrMatrix, 1);
} */


// * * * * * * * * * * * * * * * Constructors * * * * * * * * * * * * * * * * //

//- Default constractor
Foam::deviceMsrMatrix::deviceMsrMatrix()
:
    deviceCsrMatrix(),
    diagValuesPtr_(nullptr)
{}

//- Copy constractor
Foam::deviceMsrMatrix::deviceMsrMatrix(const deviceMsrMatrix& A)
:
    deviceCsrMatrix(A),
    diagValuesPtr_(nullptr)
{
    if (A.diagValuesPtr_) 
    {
        diagValuesPtr_ = A.diagValuesPtr_;
    }
}

//- Copy constractor reuse
Foam::deviceMsrMatrix::deviceMsrMatrix(deviceMsrMatrix& A, bool reuse)
:
    deviceCsrMatrix(A, reuse),
    diagValuesPtr_(nullptr)
{
    if (reuse)
    {
        if (A.diagValuesPtr_)
        {
            diagValuesPtr_ = A.diagValuesPtr_;
            A.diagValuesPtr_ = nullptr;
        }
    }
    else
    {
        if (A.diagValuesPtr_)
        {
            diagValuesPtr_ = A.diagValuesPtr_;
            A.diagValuesPtr_ = nullptr;
        }
    }
}


//- Access to coefficients
const Foam::deviceField<Foam::scalar>& Foam::deviceMsrMatrix::diagValues() const
{
    if (!diagValuesPtr_)
    {
        FatalErrorInFunction
            << "diagValuesPtr_ unallocated"
            << abort(FatalError);
    }

    return *diagValuesPtr_;
}

// * * * * * * * * * * * * * * * Operations * * * * * * * * * * * * * * * * //

//- Find permutation array and new addressing vectors (no interface)
void Foam::deviceMsrMatrix::computePermutation(const devicelduMatrix& lduMatrix)
{
    const label nCells = lduMatrix.mesh().nCells();
    const label nIntFaces = lduMatrix.mesh().nInternalFaces();
    const label offNnz = 2*nIntFaces;

    const deviceField<Foam::label>& own = lduMatrix.mesh().owner();
    const deviceField<Foam::label>& neigh = lduMatrix.mesh().neighbour();

    ownerStartPtr_ = new deviceField<Foam::label>(nCells+1, Foam::Zero);
    ldu2csrPerm_ = new deviceField<Foam::label>(offNnz);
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
        ldu2csrPerm_->data()
    );

    // Apply permutation vector to find colIndices + compute ownerStart
    applyAddressingPermutation
    (
        nCells,
        offNnz,
        ldu2csrPerm_->cdata(),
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
    ldu2csrPerm_ = new deviceField<Foam::label>(offNnz);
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
        ldu2csrPerm_->data()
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
        ldu2csrPerm_->cdata(),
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
    if(!ldu2csrPerm_)
    {
        computePermutation(lduMatrix);
    }

    label nIntFaces = lduMatrix.mesh().nInternalFaces();
    label nCells = lduMatrix.mesh().nCells();
    label offNnz = 2*nIntFaces;

    const deviceField<Foam::scalar>& upper = lduMatrix.upper();
    const deviceField<Foam::scalar>& lower = lduMatrix.lower();

    if(!valuesPtr_)
    {
        valuesPtr_ = new deviceField<Foam::scalar>(offNnz);
    }
    diagValuesPtr_ = &lduMatrix.diag();

    // Initialize valuesTmp = [(upper), (lower)]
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
        ldu2csrPerm_->cdata(),
        valuesTmp.cdata(),
        valuesPtr_->data()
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
    if(!ldu2csrPerm_)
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

    if(!valuesPtr_)
    {
        valuesPtr_ = new deviceField<Foam::scalar>(offNnz);
    }
    diagValuesPtr_ = &lduMatrix.diag();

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
        ldu2csrPerm_->cdata(),
        valuesTmp.cdata(),
        valuesPtr_->data()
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

    if(!valuesPtr_)
    {
        valuesPtr_ = new deviceField<Foam::scalar>(offNnz);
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
        ldu2csrPerm_->cdata(),
        valuesTmp.cdata(),
        valuesPtr_->data()
    );
}


// * * * * * * * * * * * * * Explicit instantiations  * * * * * * * * * * * //

// ************************************************************************* //

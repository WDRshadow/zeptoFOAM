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

#include "deviceCsrMatrix.H"
/* #include "IOstreams.H"
#include "Switch.H"
#include "objectRegistry.H"
#include "scalarIOField.H"
#include "Time.H" */
#ifdef have_cuda
#include "cudaField.H"
#include "cudaCsrMatrix.cuh"
#else
#include "cpuField.H"
#include "cpuCsrMatrix.H"
#endif
#include "kernels.H"

// * * * * * * * * * * * * * * Static Data Members * * * * * * * * * * * * * //

/* namespace Foam
{
    defineTypeNameAndDebug(deviceCsrMatrix, 1);
} */


/* // const Foam::scalar Foam::deviceCsrMatrix::defaultTolerance = 1e-6;
// template<template<class> class deviceField>
const Foam::Enum
<
    Foam::deviceCsrMatrix<deviceField>::normTypes
>
Foam::deviceCsrMatrix<deviceField>normTypesNames_
({
    { normTypes::NO_NORM, "none" },
    { normTypes::DEFAULT_NORM, "default" },
    { normTypes::L1_SCALED_NORM, "L1_scaled" },
}); */


// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

template<template<class> class deviceField>
Foam::deviceCsrMatrix<deviceField>::deviceCsrMatrix(const devicelduMatrix<deviceField>& lduMatrix)
:
    lduMatrix_(lduMatrix),
    valuesPtr_(nullptr),
    ownerStartPtr_(nullptr),
    colIndicesPtr_(nullptr),
    ldu2csrPerm_(nullptr)
{}


template<template<class> class deviceField>
Foam::deviceCsrMatrix<deviceField>::deviceCsrMatrix(const deviceCsrMatrix<deviceField>& A)
:
    lduMatrix_(A.lduMatrix_),
    valuesPtr_(nullptr),
    ownerStartPtr_(nullptr),
    colIndicesPtr_(nullptr),
    ldu2csrPerm_(nullptr)
{
    if (A.valuesPtr_)
    {
        valuesPtr_ = new deviceField<Foam::scalar>(*(A.valuesPtr_));
    }

    if (A.ownerStartPtr_)
    {
        ownerStartPtr_ = new deviceField<Foam::label>(*(A.ownerStartPtr_));
    }

    if (A.colIndicesPtr_)
    {
        colIndicesPtr_ = new deviceField<Foam::label>(*(A.colIndicesPtr_));
    }

    if (A.ldu2csrPerm_)
    {
        ldu2csrPerm_ = new deviceField<Foam::label>(*(A.ldu2csrPerm_));
    }
}


template<template<class> class deviceField>
Foam::deviceCsrMatrix<deviceField>::deviceCsrMatrix(deviceCsrMatrix<deviceField>& A, bool reuse)
:
    lduMatrix_(A.lduMatrix_),
    valuesPtr_(nullptr),
    ownerStartPtr_(nullptr),
    colIndicesPtr_(nullptr),
    ldu2csrPerm_(nullptr)
{
    if (reuse)
    {
        if (A.valuesPtr_)
        {
            valuesPtr_ = A.valuesPtr_;
            A.valuesPtr_ = nullptr;
        }

        if (A.ownerStartPtr_)
        {
            ownerStartPtr_ = A.ownerStartPtr_;
            A.ownerStartPtr_ = nullptr;
        }

        if (A.colIndicesPtr_)
        {
            colIndicesPtr_ = A.colIndicesPtr_;
            A.colIndicesPtr_ = nullptr;
        }

        if (A.ldu2csrPerm_)
        {
            ldu2csrPerm_ = A.ldu2csrPerm_;
            A.ldu2csrPerm_ = nullptr;
        }
    }
    else
    {
        if (A.valuesPtr_)
        {
            valuesPtr_ = new deviceField<Foam::scalar>(*(A.valuesPtr_));
        }

        if (A.ownerStartPtr_)
        {
            ownerStartPtr_ = new deviceField<Foam::label>(*(A.ownerStartPtr_));
        }

        if (A.colIndicesPtr_)
        {
            colIndicesPtr_ = new deviceField<Foam::label>(*(A.colIndicesPtr_));
        }

        if (A.ldu2csrPerm_)
        {
            ldu2csrPerm_ = new deviceField<Foam::label>(*(A.ldu2csrPerm_));
        }
    }
}


/* Foam::deviceCsrMatrix::deviceCsrMatrix(const lduMesh& mesh, Istream& is)
:
    lduMesh_(mesh),
    lowerPtr_(nullptr),
    diagPtr_(nullptr),
    upperPtr_(nullptr)
{
    Switch hasLow(is);
    Switch hasDiag(is);
    Switch hasUp(is);

    if (hasLow)
    {
        lowerPtr_ = new scalarField(is);
    }
    if (hasDiag)
    {
        diagPtr_ = new scalarField(is);
    }
    if (hasUp)
    {
        upperPtr_ = new scalarField(is);
    }
} */


template<template<class> class deviceField>
Foam::deviceCsrMatrix<deviceField>::~deviceCsrMatrix()
{
    if (valuesPtr_)
    {
        delete valuesPtr_;
    }

    if (ownerStartPtr_)
    {
        delete ownerStartPtr_;
    }

    if (colIndicesPtr_)
    {
        delete colIndicesPtr_;
    }
    
    if (ldu2csrPerm_)
    {
        delete ldu2csrPerm_;
    }
}


template<template<class> class deviceField>
deviceField<Foam::scalar>& Foam::deviceCsrMatrix<deviceField>::values()
{
    if (!valuesPtr_)
    {
        label nIntFaces = this->lduMatrix_.mesh().nInternalFaces();
        label nCells = this->lduMatrix_.mesh().nCells();
        valuesPtr_ = new deviceField<Foam::scalar>(nCells + 2*nIntFaces, Zero);
    }

    return *valuesPtr_;
}


template<template<class> class deviceField>
const deviceField<Foam::scalar>& Foam::deviceCsrMatrix<deviceField>::values() const
{
    if (!valuesPtr_)
    {
        FatalErrorInFunction
            << "valuesPtr_ unallocated"
            << abort(FatalError);
    }

    return *valuesPtr_;
}


// Operations

//- Find permutation array and new addressing vectors
template<template<class> class deviceField>
void Foam::deviceCsrMatrix<deviceField>::computePermutation()
{   
    const label nCells = this->lduMatrix_.mesh().nCells();
    const label nIntFaces = this->lduMatrix_.mesh().nInternalFaces();
    const label totNnz = nCells + 2*nIntFaces;
    
    const deviceField<Foam::label>& own = this->lduMatrix_.mesh().owner();
    const deviceField<Foam::label>& neigh = this->lduMatrix_.mesh().neighbour();
    
    ownerStartPtr_ = new deviceField<Foam::label>(nCells, Zero);
    ldu2csrPerm_ = new deviceField<Foam::label>(totNnz);
    colIndicesPtr_ = new deviceField<Foam::label>(totNnz);

    deviceField<Foam::label> *rowIndices = new deviceField<Foam::label>(totNnz);
    deviceField<Foam::label> *tmpPerm = new deviceField<Foam::label>(totNnz);
    deviceField<Foam::label> *rowindicesTmp = new deviceField<Foam::label>(totNnz);
    deviceField<Foam::label> *colindicesTmp = new deviceField<Foam::label>(totNnz);

    // Initialize: tmpPerm = [0, 1, ... totNnz-1]
    //             rowindicesTmp = [0, ... nCells-1, (owner), (neighbour)]
    //             colindicesTmp = [0, ... nCells-1, (neighbour), (owner)]
    //             valuesTmp = [(diag), (upper), (lower)]
    kernels::initializeAddressing
    (
        nCells,
        nIntFaces,
        totNnz,
        own.cdata(),
        neigh.cdata(),
        tmpPerm->data(),
        rowindicesTmp->data(),
        colindicesTmp->data()
    );

    // Compute sorting to obtain permutation
    kernels::computeSorting
    (
        totNnz,
        tmpPerm->data(),
        rowindicesTmp->data(),
        rowIndices->data(),
        ldu2csrPerm_->data()
    );

    // Apply permutation vector to find colIndices + compute ownerStart
    kernels::applyAddressingPermutation
    (
        nCells,
        totNnz,
        ldu2csrPerm_->cdata(),
        colindicesTmp->cdata(),
        rowIndices->cdata(),
        colIndicesPtr_->data(),
        ownerStartPtr_->data()
    );
}

//- Apply permutation to LDU values 
template<template<class> class deviceField>
void Foam::deviceCsrMatrix<deviceField>::applyPermutation()
{
    // Verify that the permutation has already been computed
    if(!ldu2csrPerm_)
    {
        computePermutation();
    }
    
    label nIntFaces = this->lduMatrix_.mesh().nInternalFaces();
    label nCells = this->lduMatrix_.mesh().nCells();
    label totNnz = nCells + 2*nIntFaces;

    const deviceField<Foam::scalar>& diag = this->lduMatrix_.diag();
    const deviceField<Foam::scalar>& upper = this->lduMatrix_.upper();
    const deviceField<Foam::scalar>& lower = this->lduMatrix_.lower();
    
    valuesPtr_ = new deviceField<Foam::scalar>(totNnz);

    // Initialize valuesTmp = [(diag), (upper), (lower)]
    deviceField<Foam::scalar> *valuesTmp = new deviceField<Foam::scalar>(totNnz);

    kernels::initializeValue
    (
        nCells,
        nIntFaces,
        diag.cdata(),
        upper.cdata(),
        lower.cdata(),
        valuesTmp->data()
    );

    // Apply permutation
    kernels::applyValuePermutation
    (
        totNnz,
        ldu2csrPerm_->cdata(),
        valuesTmp->cdata(),
        valuesPtr_->data()
    );

}


// * * * * * * * * * * * * * Explicit instantiations  * * * * * * * * * * * //

#ifdef have_cuda
template class Foam::deviceCsrMatrix<Foam::cudaField>;
#else
template class Foam::deviceCsrMatrix<Foam::cpuField>;
#endif

// ************************************************************************* //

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
Foam::deviceCsrMatrix<deviceField>::deviceCsrMatrix()
:
    valuesPtr_(nullptr),
    ownerStartPtr_(nullptr),
    colIndicesPtr_(nullptr),
    ldu2csrPerm_(nullptr)
{}


template<template<class> class deviceField>
Foam::deviceCsrMatrix<deviceField>::deviceCsrMatrix(const deviceCsrMatrix<deviceField>& A)
:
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
        // delete valuesPtr_;
    }

    if (ownerStartPtr_)
    {
        // delete ownerStartPtr_;
        // cudaFree(ownerStartPtr_);
    }

    if (colIndicesPtr_)
    {
        // delete colIndicesPtr_;
    }

    if (ldu2csrPerm_)
    {
        // delete ldu2csrPerm_;
    }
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

//- Deallocate useless addressing pointer
template<template<class> class deviceField>
void Foam::deviceCsrMatrix<deviceField>::clearAddressing()
{
    if (ownerStartPtr_)
    {
        delete ownerStartPtr_;
        // cudaFree(ownerStartPtr_);
    }

    if (colIndicesPtr_)
    {
        delete colIndicesPtr_;
    }
}


// * * * * * * * * * * * * * Explicit instantiations  * * * * * * * * * * * //

// ************************************************************************* //

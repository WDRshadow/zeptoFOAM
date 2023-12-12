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

#include "devicelduMatrix.H"
/* #include "IOstreams.H"
#include "Switch.H"
#include "objectRegistry.H"
#include "scalarIOField.H"
#include "Time.H" */
#ifdef have_cuda
#include "cudaField.H"
#include "cudalduMatrix.cuh"
#else
#include "cpuField.H"
#include "cpulduMatrix.H"
#endif
#include "kernels.H"

// * * * * * * * * * * * * * * Static Data Members * * * * * * * * * * * * * //

/* namespace Foam
{
    defineTypeNameAndDebug(devicelduMatrix, 1);
} */


/* // const Foam::scalar Foam::devicelduMatrix::defaultTolerance = 1e-6;
// template<template<class> class deviceField>
const Foam::Enum
<
    Foam::devicelduMatrix<deviceField>::normTypes
>
Foam::devicelduMatrix<deviceField>normTypesNames_
({
    { normTypes::NO_NORM, "none" },
    { normTypes::DEFAULT_NORM, "default" },
    { normTypes::L1_SCALED_NORM, "L1_scaled" },
}); */


// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

template<template<class> class deviceField>
Foam::devicelduMatrix<deviceField>::devicelduMatrix(const deviceMesh<deviceField>& mesh)
:
    mesh_(mesh),
    lowerPtr_(nullptr),
    diagPtr_(nullptr),
    upperPtr_(nullptr)
{}


template<template<class> class deviceField>
Foam::devicelduMatrix<deviceField>::devicelduMatrix(const devicelduMatrix<deviceField>& A)
:
    mesh_(A.mesh_),
    lowerPtr_(nullptr),
    diagPtr_(nullptr),
    upperPtr_(nullptr)
{
    if (A.lowerPtr_)
    {
        lowerPtr_ = new deviceField<Foam::scalar>(*(A.lowerPtr_));
    }

    if (A.diagPtr_)
    {
        diagPtr_ = new deviceField<Foam::scalar>(*(A.diagPtr_));
    }

    if (A.upperPtr_)
    {
        upperPtr_ = new deviceField<Foam::scalar>(*(A.upperPtr_));
    }
}


template<template<class> class deviceField>
Foam::devicelduMatrix<deviceField>::devicelduMatrix(devicelduMatrix<deviceField>& A, bool reuse)
:
    mesh_(A.mesh_),
    lowerPtr_(nullptr),
    diagPtr_(nullptr),
    upperPtr_(nullptr)
{
    if (reuse)
    {
        if (A.lowerPtr_)
        {
            lowerPtr_ = A.lowerPtr_;
            A.lowerPtr_ = nullptr;
        }

        if (A.diagPtr_)
        {
            diagPtr_ = A.diagPtr_;
            A.diagPtr_ = nullptr;
        }

        if (A.upperPtr_)
        {
            upperPtr_ = A.upperPtr_;
            A.upperPtr_ = nullptr;
        }
    }
    else
    {
        if (A.lowerPtr_)
        {
            lowerPtr_ = new deviceField<Foam::scalar>(*(A.lowerPtr_));
        }

        if (A.diagPtr_)
        {
            diagPtr_ = new deviceField<Foam::scalar>(*(A.diagPtr_));
        }

        if (A.upperPtr_)
        {
            upperPtr_ = new deviceField<Foam::scalar>(*(A.upperPtr_));
        }
    }
}


/* Foam::devicelduMatrix::devicelduMatrix(const lduMesh& mesh, Istream& is)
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
Foam::devicelduMatrix<deviceField>::~devicelduMatrix()
{
    if (lowerPtr_)
    {
        delete lowerPtr_;
    }

    if (diagPtr_)
    {
        delete diagPtr_;
    }

    if (upperPtr_)
    {
        delete upperPtr_;
    }
}


template<template<class> class deviceField>
deviceField<Foam::scalar>& Foam::devicelduMatrix<deviceField>::lower()
{
    if (!lowerPtr_)
    {
        if (upperPtr_)
        {
            lowerPtr_ = new deviceField<Foam::scalar>(*upperPtr_);
        }
        else
        {
            lowerPtr_ = new deviceField<Foam::scalar>(this->mesh_.nInternalFaces(), Zero);
        }
    }

    return *lowerPtr_;
}

template<template<class> class deviceField>
deviceField<Foam::scalar>& Foam::devicelduMatrix<deviceField>::diag()
{
    if (!diagPtr_)
    {
        diagPtr_ = new deviceField<Foam::scalar>(this->mesh_.nCells(), Zero);
    }

    return *diagPtr_;
}


template<template<class> class deviceField>
deviceField<Foam::scalar>& Foam::devicelduMatrix<deviceField>::upper()
{
    if (!upperPtr_)
    {
        if (lowerPtr_)
        {
            upperPtr_ = new deviceField<Foam::scalar>(*lowerPtr_);
        }
        else
        {
            upperPtr_ = new deviceField<Foam::scalar>(this->mesh_.nInternalFaces(), Zero);
        }
    }

    return *upperPtr_;
}


template<template<class> class deviceField>
deviceField<Foam::scalar>& Foam::devicelduMatrix<deviceField>::lower(const label nCoeffs)
{
    if (!lowerPtr_)
    {
        if (upperPtr_)
        {
            lowerPtr_ = new deviceField<Foam::scalar>(*upperPtr_);
        }
        else
        {
            lowerPtr_ = new deviceField<Foam::scalar>(nCoeffs, Zero);
        }
    }

    return *lowerPtr_;
}


template<template<class> class deviceField>
deviceField<Foam::scalar>& Foam::devicelduMatrix<deviceField>::diag(const label size)
{
    if (!diagPtr_)
    {
        diagPtr_ = new deviceField<Foam::scalar>(size, Zero);
    }

    return *diagPtr_;
}


template<template<class> class deviceField>
deviceField<Foam::scalar>& Foam::devicelduMatrix<deviceField>::upper(const label nCoeffs)
{
    if (!upperPtr_)
    {
        if (lowerPtr_)
        {
            upperPtr_ = new deviceField<Foam::scalar>(*lowerPtr_);
        }
        else
        {
            upperPtr_ = new deviceField<Foam::scalar>(nCoeffs, Zero);
        }
    }

    return *upperPtr_;
}


template<template<class> class deviceField>
const deviceField<Foam::scalar>& Foam::devicelduMatrix<deviceField>::lower() const
{
    if (!lowerPtr_ && !upperPtr_)
    {
        FatalErrorInFunction
            << "lowerPtr_ or upperPtr_ unallocated"
            << abort(FatalError);
    }

    if (lowerPtr_)
    {
        return *lowerPtr_;
    }
    else
    {
        return *upperPtr_;
    }
}


template<template<class> class deviceField>
const deviceField<Foam::scalar>& Foam::devicelduMatrix<deviceField>::diag() const
{
    if (!diagPtr_)
    {
        FatalErrorInFunction
            << "diagPtr_ unallocated"
            << abort(FatalError);
    }

    return *diagPtr_;
}


template<template<class> class deviceField>
const deviceField<Foam::scalar>& Foam::devicelduMatrix<deviceField>::upper() const
{
    if (!lowerPtr_ && !upperPtr_)
    {
        FatalErrorInFunction
            << "lowerPtr_ or upperPtr_ unallocated"
            << abort(FatalError);
    }

    if (upperPtr_)
    {
        return *upperPtr_;
    }
    else
    {
        return *lowerPtr_;
    }
}

// Operations

//- Matrix multiplication with updated interfaces.
template<template<class> class deviceField>
void Foam::devicelduMatrix<deviceField>::Amul
(
    deviceField<scalar>& Apsi,
    const deviceField<scalar>& psi
    /* const FieldField<Field, scalar>&,
    const lduInterfaceFieldPtrsList&,
    const direction cmpt */
) const
{
    kernels::computeAmul
    (
        this->mesh_.nCells(),
        this->mesh_.nInternalFaces(),
        this->mesh_.owner().cdata(),
        this->mesh_.neighbour().cdata(),
        this->diagPtr_->cdata(),
        this->upperPtr_->cdata(),
        this->lowerPtr_->cdata(),
        psi.cdata(),
        Apsi.data()
    );
    deviceSynchronize();
    return;
}

//- Sum the coefficients on each row of the matrix
template<template<class> class deviceField>
void Foam::devicelduMatrix<deviceField>::sumA
(
    deviceField<scalar>& sumA
) const
{
    kernels::computeSumA
    (
        this->mesh_.nCells(),
        this->mesh_.nInternalFaces(),
        this->mesh_.owner().cdata(),
        this->mesh_.neighbour().cdata(),
        this->diagPtr_->cdata(),
        this->upperPtr_->cdata(),
        this->lowerPtr_->cdata(),
        sumA.data()
    );
    return;
}

/* void Foam::devicelduMatrix::setResidualField
(
    const scalarField& residual,
    const word& fieldName,
    const bool initial
) const
{
    if (!mesh().hasDb())
    {
        return;
    }

    scalarIOField* residualPtr =
        mesh().thisDb().getObjectPtr<scalarIOField>
        (
            initial
          ? IOobject::scopedName("initialResidual", fieldName)
          : IOobject::scopedName("residual", fieldName)
        );

    if (residualPtr)
    {
        const IOdictionary* dataPtr =
            mesh().thisDb().findObject<IOdictionary>("data");

        if (dataPtr)
        {
            if (initial && dataPtr->found("firstIteration"))
            {
                *residualPtr = residual;
                DebugInfo
                    << "Setting residual field for first solver iteration "
                    << "for solver field: " << fieldName << endl;
            }
        }
        else
        {
            *residualPtr = residual;
            DebugInfo
                << "Setting residual field for solver field "
                << fieldName << endl;
        }
    }
} */


// // * * * * * * * * * * * * * * * Friend Operators  * * * * * * * * * * * * * //

/* Foam::Ostream& Foam::operator<<(Ostream& os, const devicelduMatrix& ldum)
{
    Switch hasLow = ldum.hasLower();
    Switch hasDiag = ldum.hasDiag();
    Switch hasUp = ldum.hasUpper();

    os  << hasLow << token::SPACE << hasDiag << token::SPACE
        << hasUp << token::SPACE;

    if (hasLow)
    {
        os  << ldum.lower();
    }

    if (hasDiag)
    {
        os  << ldum.diag();
    }

    if (hasUp)
    {
        os  << ldum.upper();
    }

    os.check(FUNCTION_NAME);

    return os;
} */


/* Foam::Ostream& Foam::operator<<
(
    Ostream& os,
    const InfoProxy<devicelduMatrix>& iproxy
)
{
    const auto& ldum = *iproxy;

    Switch hasLow = ldum.hasLower();
    Switch hasDiag = ldum.hasDiag();
    Switch hasUp = ldum.hasUpper();

    os  << "Lower:" << hasLow
        << " Diag:" << hasDiag
        << " Upper:" << hasUp << endl;

    if (hasLow)
    {
        os  << "lower:" << ldum.lower().size() << endl;
    }
    if (hasDiag)
    {
        os  << "diag :" << ldum.diag().size() << endl;
    }
    if (hasUp)
    {
        os  << "upper:" << ldum.upper().size() << endl;
    }


    if (hasLow)
    {
       os  << "lower contents:" << endl;
       forAll(ldum.lower(), i)
       {
           os  << "i:" << i << "\t" << ldum.lower()[i] << endl;
       }
       os  << endl;
    }
    if (hasDiag)
    {
       os  << "diag contents:" << endl;
       forAll(ldum.diag(), i)
       {
           os  << "i:" << i << "\t" << ldum.diag()[i] << endl;
       }
       os  << endl;
    }
    if (hasUp)
    {
       os  << "upper contents:" << endl;
       forAll(ldum.upper(), i)
       {
           os  << "i:" << i << "\t" << ldum.upper()[i] << endl;
       }
       os  << endl;
    }

    os.check(FUNCTION_NAME);

    return os;
} */

// * * * * * * * * * * * * * Explicit instantiations  * * * * * * * * * * * //

#ifdef have_cuda
template class Foam::devicelduMatrix<Foam::cudaField>;
#else
template class Foam::devicelduMatrix<Foam::cpuField>;
#endif

// ************************************************************************* //

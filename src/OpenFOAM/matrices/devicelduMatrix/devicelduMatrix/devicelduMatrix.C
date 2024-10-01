/*---------------------------------------------------------------------------*\
-------------------------------------------------------------------------------
    Copyright (C) 2023-2024 CINECA
    Copyright (C) 2011-2017 OpenFOAM Foundation
    Copyright (C) 2019-2021 OpenCFD Ltd.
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

#include "devicelduMatrix.H"

#ifdef have_cuda
Foam::devicelduMatrixExecutor Foam::devicelduMatrix::exec_ = cudalduMatrixExecutor();
#else
Foam::devicelduMatrixExecutor Foam::devicelduMatrix::exec_ = cpulduMatrixExecutor();
#endif

// * * * * * * * * * * * * * * Static Data Members * * * * * * * * * * * * * //

namespace Foam
{
    defineTypeNameAndDebug(devicelduMatrix, 0);
}


/* // const Foam::scalar Foam::devicelduMatrix::defaultTolerance = 1e-6;
// template<template<class> class deviceField>
const Foam::Enum
<
    Foam::devicelduMatrix::normTypes
>
Foam::devicelduMatrixnormTypesNames_
({
    { normTypes::NO_NORM, "none" },
    { normTypes::DEFAULT_NORM, "default" },
    { normTypes::L1_SCALED_NORM, "L1_scaled" },
}); */


// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

Foam::devicelduMatrix::devicelduMatrix(const deviceMesh& mesh)
:
    mesh_(mesh),
    lowerPtr_(nullptr),
    diagPtr_(nullptr),
    upperPtr_(nullptr)
{}

Foam::devicelduMatrix::devicelduMatrix(const devicelduMatrix& A)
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

Foam::devicelduMatrix::devicelduMatrix(devicelduMatrix& A, bool reuse)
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

Foam::devicelduMatrix::~devicelduMatrix()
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

Foam::deviceField<Foam::scalar>& Foam::devicelduMatrix::lower(bool init)
{
    if (!lowerPtr_)
    {
        if (upperPtr_)
        {
            lowerPtr_ = new deviceField<Foam::scalar>(*upperPtr_);
        }
        else
        {
            if (init)
            {
                lowerPtr_ = new deviceField<Foam::scalar>(this->mesh_.nInternalFaces(), Zero);
            }
            else
            {
                lowerPtr_ = new deviceField<Foam::scalar>(this->mesh_.nInternalFaces());
            }
        }
    }

    return *lowerPtr_;
}

Foam::deviceField<Foam::scalar>& Foam::devicelduMatrix::diag(bool init)
{
    if (!diagPtr_)
    {
        if (init)
        {
            diagPtr_ = new deviceField<Foam::scalar>(this->mesh_.nCells(), Zero);
        }
        else
        {
            diagPtr_ = new deviceField<Foam::scalar>(this->mesh_.nCells());
        }
    }

    return *diagPtr_;
}

Foam::deviceField<Foam::scalar>& Foam::devicelduMatrix::upper(bool init)
{
    if (!upperPtr_)
    {
        if (lowerPtr_)
        {
            upperPtr_ = new deviceField<Foam::scalar>(*lowerPtr_);
        }
        else
        {
            if (init)
            {
                upperPtr_ = new deviceField<Foam::scalar>(this->mesh_.nInternalFaces(), Zero);
            }
            else
            {
                upperPtr_ = new deviceField<Foam::scalar>(this->mesh_.nInternalFaces());
            }
        }
    }

    return *upperPtr_;
}

Foam::deviceField<Foam::scalar>& Foam::devicelduMatrix::lower(const label nCoeffs)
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

Foam::deviceField<Foam::scalar>& Foam::devicelduMatrix::diag(const label size)
{
    if (!diagPtr_)
    {
        diagPtr_ = new deviceField<Foam::scalar>(size, Zero);
    }

    return *diagPtr_;
}

Foam::deviceField<Foam::scalar>& Foam::devicelduMatrix::upper(const label nCoeffs)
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

const Foam::deviceField<Foam::scalar>& Foam::devicelduMatrix::lower() const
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

const Foam::deviceField<Foam::scalar>& Foam::devicelduMatrix::diag() const
{
    if (!diagPtr_)
    {
        FatalErrorInFunction
            << "diagPtr_ unallocated"
            << abort(FatalError);
    }

    return *diagPtr_;
}

const Foam::deviceField<Foam::scalar>& Foam::devicelduMatrix::upper() const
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

void Foam::devicelduMatrix::negate()
{
    if (lowerPtr_)
    {
        lowerPtr_->negate();
    }

    if (upperPtr_)
    {
        upperPtr_->negate();
    }

    if (diagPtr_)
    {
        diagPtr_->negate();
    }
}

//- Sum the coefficients on each row of the matrix
void Foam::devicelduMatrix::sumA
(
    deviceField<scalar>& sumA
) const
{
    sumA = this->diag();

    std::visit
    (
        [
            this,
            &sumA
        ]
        (const auto& exec)
        {
            exec.computeSumDiag
            (
                *this,
                sumA
            );
        },
        exec_
    );
}

//- Sum the coefficients on each row of the matrix
void Foam::devicelduMatrix::sumA
(
    deviceField<scalar>& sumA,
    const FieldField<deviceField, scalar>& interfaceBouCoeffs,
    const UPtrList<const devicelduInterfaceField>& interfaces

) const
{

    //- Sum the coefficients on each row of the matrix
    this->sumA(sumA);

    // Add the interface internal coefficients to diagonal
    // and the interface boundary coefficients to the sum-off-diagonal
    forAll(interfaces, patchi)
    {
        if (interfaces.set(patchi))
        {
            const deviceField<scalar>& pCoeffs = interfaceBouCoeffs[patchi];

            std::visit
            (
                [
                    this,
                    patchi,
                    &pCoeffs,
                    &sumA
                ]
                (const auto& exec)
                {
                    exec.computeSumAInterfaces
                    (
                        *this,
                        patchi,
                        pCoeffs,
                        sumA
                    );
                },
                exec_
            );

        }
    }

    return;
}

void Foam::devicelduMatrix::Amul
(
    deviceField<scalar>& Apsi,
    const deviceField<scalar>& psi,
    const FieldField<deviceField, scalar>& interfaceBouCoeffs,
    const UPtrList<const devicelduInterfaceField>& interfaces,
    const direction cmpt
) const
{
    const label startRequest = UPstream::nRequests();

    // Initialise the update of interfaced interfaces
    initMatrixInterfaces
    (
        true,
        interfaceBouCoeffs,
        interfaces,
        psi,
        Apsi,
        cmpt
    );

    std::visit
    (
        [
            this,
            &psi,
            &Apsi
        ]
        (const auto& exec)
        {
            exec.computeAmulDiag
            (
                *this,
                psi,
                Apsi
            );
        },
        exec_
    );

    std::visit
    (
        [
            this,
            &psi,
            &Apsi
        ]
        (const auto& exec)
        {
            exec.computeAmulOffDiag
            (
                *this,
                psi,
                Apsi
            );
        },
        exec_
    );

    // Update interface interfaces
    updateMatrixInterfaces
    (
        true,
        interfaceBouCoeffs,
        interfaces,
        psi,
        Apsi,
        cmpt,
        startRequest
    );

    return;
}

void Foam::devicelduMatrix::Tmul
(
    deviceField<scalar>& Apsi,
    const deviceField<scalar>& psi,
    const FieldField<deviceField, scalar>& interfaceIntCoeffs,
    const UPtrList<const devicelduInterfaceField>& interfaces,
    const direction cmpt
) const
{
    const label startRequest = UPstream::nRequests();

    // Initialise the update of interfaced interfaces
    initMatrixInterfaces
    (
        true,
        interfaceIntCoeffs,
        interfaces,
        psi,
        Apsi,
        cmpt
    );

    std::visit
    (
        [
            this,
            &psi,
            &Apsi
        ]
        (const auto& exec)
        {
            exec.computeAmulDiag
            (
                *this,
                psi,
                Apsi
            );
        },
        exec_
    );

    std::visit
    (
        [
            this,
            &psi,
            &Apsi
        ]
        (const auto& exec)
        {
            exec.computeTmulOffDiag
            (
                *this,
                psi,
                Apsi
            );
        },
        exec_
    );

    // Update interface interfaces
    updateMatrixInterfaces
    (
        true,
        interfaceIntCoeffs,
        interfaces,
        psi,
        Apsi,
        cmpt,
        startRequest
    );

    return;
}

Foam::tmp<Foam::deviceField<Foam::scalar>> Foam::devicelduMatrix::H1() const
{
    tmp<deviceField<scalar>> tH1
    (
        new deviceField<scalar>(this->mesh().nCells(), Zero)
    );
    deviceField<scalar>& H1 = tH1.ref();

    if (lowerPtr_ || upperPtr_)
    {
        std::visit
        (
            [
                this,
                &H1
            ]
            (const auto& exec)
            {
                exec.computeH1
                (
                    *this,
                    H1
                );
            },
            exec_
        );
    }

    return tH1;
}

Foam::scalar Foam::devicelduMatrix::solver::normFactor
(
    const deviceField<scalar>& psi,
    const deviceField<scalar>& source,
    const deviceField<scalar>& Apsi,
    deviceField<scalar>& tmpField
) const
{
    // --- Calculate A dot reference value of psi
    //matrix_.sumA(tmpField);
    matrix_.sumA(tmpField, this->interfaceBouCoeffs_, this->interfaces_);

    label psiSize = psi.size();
    scalar psiSum = sum(psi);
    sumReduce(psiSum, psiSize, UPstream::msgType(), this->matrix().mesh().openFoamMesh().comm());

    tmpField *= psiSum/psiSize;

    scalar result = 0;
    deviceField<scalar> temp(1);
    temp.copyIn(&result);

    const label size = psi.size();

    std::visit
    (
        [
            size,
            &Apsi,
            &tmpField,
            &source,
            &temp
        ]
        (const auto& exec)
        {
            exec.computeNormFactor
            (
                size,
                Apsi,
                tmpField,
                source,
                temp
            );
        },
        exec_
    );

    temp.copyOut(&result);
    reduce(result, sumOp<scalar>(), UPstream::msgType(), this->matrix().mesh().openFoamMesh().comm());
    return result + solverPerformance::small_;

    // Equivalent at convergence:
    // return 2*gSumMag(source) + solverPerformance::small_;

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

// ************************************************************************* //

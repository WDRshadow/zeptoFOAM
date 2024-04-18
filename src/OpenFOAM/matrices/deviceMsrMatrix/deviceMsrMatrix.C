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
    offDiagValuesPtr_(nullptr),
    ownerStartPtr_(nullptr),
    colIndicesPtr_(nullptr),
    ldu2msrPerm_(nullptr)
{}

//- Copy constractor
Foam::deviceMsrMatrix::deviceMsrMatrix(const deviceMsrMatrix& A)
:
    offDiagValuesPtr_(nullptr),
    ownerStartPtr_(nullptr),
    colIndicesPtr_(nullptr),
    ldu2msrPerm_(nullptr)
{
    if (A.offDiagValuesPtr_)
    {
        offDiagValuesPtr_ = new deviceField<Foam::scalar>(*(A.offDiagValuesPtr_));
    }

    if (A.ownerStartPtr_)
    {
        ownerStartPtr_ = new deviceField<Foam::label>(*(A.ownerStartPtr_));
    }

    if (A.colIndicesPtr_)
    {
        colIndicesPtr_ = new deviceField<Foam::label>(*(A.colIndicesPtr_));
    }

    if (A.ldu2msrPerm_)
    {
        ldu2msrPerm_ = new deviceField<Foam::label>(*(A.ldu2msrPerm_));
    }
}

//- Copy constractor reuse
Foam::deviceMsrMatrix::deviceMsrMatrix(deviceMsrMatrix& A, bool reuse)
:
    offDiagValuesPtr_(nullptr),
    ownerStartPtr_(nullptr),
    colIndicesPtr_(nullptr),
    ldu2msrPerm_(nullptr)
{
    if (reuse)
    {
        if (A.offDiagValuesPtr_)
        {
            offDiagValuesPtr_ = A.offDiagValuesPtr_;
            A.offDiagValuesPtr_ = nullptr;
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

        if (A.ldu2msrPerm_)
        {
            ldu2msrPerm_ = A.ldu2msrPerm_;
            A.ldu2msrPerm_ = nullptr;
        }
    }
    else
    {
        if (A.offDiagValuesPtr_)
        {
            offDiagValuesPtr_ = new deviceField<Foam::scalar>(*(A.offDiagValuesPtr_));
        }

        if (A.ownerStartPtr_)
        {
            ownerStartPtr_ = new deviceField<Foam::label>(*(A.ownerStartPtr_));
        }

        if (A.colIndicesPtr_)
        {
            colIndicesPtr_ = new deviceField<Foam::label>(*(A.colIndicesPtr_));
        }

        if (A.ldu2msrPerm_)
        {
            ldu2msrPerm_ = new deviceField<Foam::label>(*(A.ldu2msrPerm_));
        }
    }
}

// * * * * * * * * * * * * * * * Operations * * * * * * * * * * * * * * * * //

//- Finalization
void Foam::deviceMsrMatrix::finalize()
{
    if (offDiagValuesPtr_)
    {
        delete offDiagValuesPtr_;
    }

    if (ownerStartPtr_)
    {
        // delete ownerStartPtr_;
    }

    if (colIndicesPtr_)
    {
        // delete colIndicesPtr_;
    }

    if (ldu2msrPerm_)
    {
        delete ldu2msrPerm_;
    }
}


const Foam::deviceField<Foam::scalar>& Foam::deviceMsrMatrix::offDiagValues() const
{
    if (!offDiagValuesPtr_)
    {
        FatalErrorInFunction
            << "offDiagValuesPtr_ unallocated"
            << abort(FatalError);
    }

    return *offDiagValuesPtr_;
}


//- Deallocate useless addressing pointer
void Foam::deviceMsrMatrix::clearAddressing()
{
    if (ownerStartPtr_)
    {
        delete ownerStartPtr_;
    }

    if (colIndicesPtr_)
    {
        delete colIndicesPtr_;
    }
}


// * * * * * * * * * * * * * Explicit instantiations  * * * * * * * * * * * //

// ************************************************************************* //

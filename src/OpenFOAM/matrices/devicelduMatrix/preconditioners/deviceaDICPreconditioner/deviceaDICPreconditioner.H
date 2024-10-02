/*---------------------------------------------------------------------------*\
-------------------------------------------------------------------------------
    Copyright (C) 2011 OpenFOAM Foundation
    Copyright (C) 2019 OpenCFD Ltd.
    Copyright (C) 2023-2024 Cineca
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

Class
    Foam::deviceaDICPreconditioner

Group
    grpLduMatrixPreconditioners

Description
    Explicit approximation of OpenFOAM's simplified diagonal-based incomplete
    Cholesky preconditioner for symmetric matrices (symmetric equivalent of aDILU,
    reuses the same executors). The approximate reciprocal of the preconditioned
    diagonal is calculated and stored.

SourceFiles
    deviceaDICPreconditioner.C

\*---------------------------------------------------------------------------*/

#ifndef deviceaDICPreconditioner_H
#define deviceaDICPreconditioner_H

#include "devicelduMatrix.H"
#include "deviceaDILUPreconditionerExecutor.H"

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

namespace Foam
{

/*---------------------------------------------------------------------------*\
                    Class deviceaDICPreconditioner Declaration
\*---------------------------------------------------------------------------*/

class deviceaDICPreconditioner
:
    public devicelduMatrix::preconditioner
{
    // Executor associated with deviceaDICPreconditioner. (CPU, GPU, openMP, etc.)
    static deviceaDILUPreconditionerExecutor exec_;

    // Private data

        //- The reciprocal preconditioned diagonal
        deviceField<scalar> rD_;


public:

    //- Runtime type information
    TypeName("aDIC");


    // Constructors

        //- Construct from matrix components and preconditioner solver controls
        deviceaDICPreconditioner
        (
            const devicelduMatrix::solver&,
            const dictionary& solverControlsUnused
        );


    //- Destructor
    virtual ~deviceaDICPreconditioner() = default;


    // Member Functions

        //- Calculate the reciprocal of the preconditioned diagonal
        void calcReciprocalD(deviceField<scalar>&, const devicelduMatrix&);

        //- Return wA the preconditioned form of residual rA
        virtual void precondition
        (
            deviceField<scalar>& wA,
            const deviceField<scalar>& rA,
            const direction cmpt=0
        ) const;

};


// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

} // End namespace Foam

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

#endif

// ************************************************************************* //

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
    Foam::deviceaDILUPreconditioner

Group
    grpLduMatrixPreconditioners

Description
    Explicit approximation of OpenFOAM's simplified diagonal-based incomplete
    LU preconditioner for asymmetric matrices.  The approximate reciprocal
    of the preconditioned diagonal is calculated and stored.

SourceFiles
    deviceaDILUPreconditioner.C

\*---------------------------------------------------------------------------*/

#ifndef deviceaDILUPreconditioner_H
#define deviceaDILUPreconditioner_H

#include "devicelduMatrix.H"
#include "deviceaDILUPreconditionerExecutor.H"

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

namespace Foam
{

/*---------------------------------------------------------------------------*\
                    Class deviceaDILUPreconditioner Declaration
\*---------------------------------------------------------------------------*/

class deviceaDILUPreconditioner
:
    public devicelduMatrix::preconditioner
{
    // Executor associated with deviceaDILUPreconditioner. (CPU, GPU, openMP, etc.)
    static deviceaDILUPreconditionerExecutor exec_;

    // Private data

        //- The reciprocal preconditioned diagonal
        deviceField<scalar> rD_;


public:

    //- Runtime type information
    TypeName("aDILU");


    // Constructors

        //- Construct from matrix components and preconditioner solver controls
        deviceaDILUPreconditioner
        (
            const devicelduMatrix::solver&,
            const dictionary& solverControlsUnused
        );


    //- Destructor
    virtual ~deviceaDILUPreconditioner() = default;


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

        //- Return wT the transpose-matrix preconditioned form of residual rT.
        virtual void preconditionT
        (
            deviceField<scalar>& wT,
            const deviceField<scalar>& rT,
            const direction cmpt=0
        ) const;
};


// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

} // End namespace Foam

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

#endif

// ************************************************************************* //

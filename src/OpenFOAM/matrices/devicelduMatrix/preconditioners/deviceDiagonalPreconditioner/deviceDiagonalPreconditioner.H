/*---------------------------------------------------------------------------*\
-------------------------------------------------------------------------------
    Copyright (C) 2023-2024 CINECA
    Copyright (C) 2011 OpenFOAM Foundation
    Copyright (C) 2019 OpenCFD Ltd.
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
    Foam::deviceDiagonalPreconditioner

Group
    grpLduMatrixPreconditioners

Description
    Diagonal preconditioner for both symmetric and asymmetric matrices, device
    version.

    The reciprocal of the diagonal is calculated and stored for reuse
    because on most systems '*' is faster than '/'.

SourceFiles
    deviceDiagonalPreconditioner.C

\*---------------------------------------------------------------------------*/

#ifndef device_Diagonal_Preconditioner_H
#define device_Diagonal_Preconditioner_H

#include "direction.H"
#include "devicelduMatrix.H"
#include "deviceField.H"
#include "deviceDiagonalPreconditionerExecutor.H"

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

namespace Foam
{

/*---------------------------------------------------------------------------*\
                Class deviceDiagonalPreconditioner Declaration
\*---------------------------------------------------------------------------*/

class deviceDiagonalPreconditioner
:
    public devicelduMatrix::preconditioner
{
    // Executor associated with deviceDiagonalPreconditioner. (CPU, GPU, openMP, etc.)
    static deviceDiagonalPreconditionerExecutor exec_;

    // Private data

        //- The reciprocal diagonal
        deviceField<scalar> rD;


    // Private Member Functions

        //- No copy construct
        deviceDiagonalPreconditioner(const deviceDiagonalPreconditioner&) = delete;

        //- No copy assignment
        void operator=(const deviceDiagonalPreconditioner&) = delete;


public:

    //- Runtime type information
    TypeName("diagonal");


    // Constructors

        //- Construct from matrix components and preconditioner solver controls
        deviceDiagonalPreconditioner
        (
            const typename devicelduMatrix::solver&,
            const dictionary& solverControlsUnused
        );


    //- Destructor
    virtual ~deviceDiagonalPreconditioner() = default;


    // Member Functions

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
        ) const
        {
            return precondition(wT, rT, cmpt);
        }
};


// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

} // End namespace Foam

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

#endif

// ************************************************************************* //

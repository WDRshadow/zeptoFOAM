/*---------------------------------------------------------------------------*\
-------------------------------------------------------------------------------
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
    Foam::deviceAINVPreconditioner

Group
    grpLduMatrixPreconditioners

Description
    AINV Preconditioner: wA = (1/diag)*(rA - (lower+upper)*(1/diag)*rA)

    Two relaxation parameters, alpha and beta, can be provided:
    wA = (1/diag)*(alpha*rA - beta*(lower+upper)*(1/diag)*rA)

Reference:
    Benzi, M. and Meyer, C. D. and Tuma, M. (1996). A Sparse
    Approximate Inverse Preconditioner For The Conjugate Gradient Method.
    SIAM J Sci Comput. 17. 10.1137/S1064827594271421.

SourceFiles
    deviceAINVPreconditioner.C

\*---------------------------------------------------------------------------*/

#ifndef deviceAINVPreconditioner_H
#define deviceAINVPreconditioner_H

#include "devicelduMatrix.H"
#include "devicelduMatrixExecutor.H"

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

namespace Foam
{

/*---------------------------------------------------------------------------*\
                    Class deviceAINVPreconditioner Declaration
\*---------------------------------------------------------------------------*/

class deviceAINVPreconditioner
:
    public devicelduMatrix::preconditioner
{
    // Executor associated with devicelduMatrix. (CPU, GPU, openMP, etc.)
    static devicelduMatrixExecutor exec_;

    // Private data

        //- The reciprocal preconditioned diagonal
        deviceField<scalar> rD_;

        //- Parameters
        scalar alpha_;
        scalar beta_;

public:

    //- Runtime type information
    TypeName("AINV");


    // Constructors

        //- Construct from matrix components and preconditioner solver controls
        deviceAINVPreconditioner
        (
            const devicelduMatrix::solver&,
            const dictionary& solverControlsUnused
        );


    //- Destructor
    virtual ~deviceAINVPreconditioner() = default;


    // Member Functions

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

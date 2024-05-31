/*---------------------------------------------------------------------------*\
-------------------------------------------------------------------------------
    Copyright (C) 2023-2024 CINECA
    Copyright (C) 2011-2015 OpenFOAM Foundation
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

#include "deviceDiagonalPreconditioner.H"

// * * * * * * * * * * * * * * Static Data Members * * * * * * * * * * * * * //

#ifdef have_cuda
Foam::deviceDiagonalPreconditionerExecutor Foam::deviceDiagonalPreconditioner::exec_ = cudaDiagonalPreconditionerExecutor();
#else
Foam::deviceDiagonalPreconditionerExecutor Foam::deviceDiagonalPreconditioner::exec_ = cpuDiagonalPreconditionerExecutor();
#endif

namespace Foam
{

defineTypeNameAndDebug(deviceDiagonalPreconditioner, 0);

devicelduMatrix::preconditioner::
    addsymMatrixConstructorToTable<deviceDiagonalPreconditioner>
    adddeviceDiagonalPreconditionerSymMatrixConstructorToTable_;

devicelduMatrix::preconditioner::
    addasymMatrixConstructorToTable<deviceDiagonalPreconditioner>
    adddeviceDiagonalPreconditionerAsymMatrixConstructorToTable_;

}


// * * * * * * * * * * * * * * * * Constructors  * * * * * * * * * * * * * * //

Foam::deviceDiagonalPreconditioner::deviceDiagonalPreconditioner
(
    const typename devicelduMatrix::solver& sol,
    const dictionary&
)
:
    devicelduMatrix::preconditioner(sol),
    rD(sol.matrix().diag().size())
{
    const deviceField<scalar>& D = sol.matrix().diag();
    deviceField<scalar>& rDRef = this->rD;

    std::visit
    (
        [
            &D,
            &rDRef
        ]
        (const auto& exec)
        {
            exec.initializePreconditioner
            (
                D,
                rDRef
            );
        },
        exec_
    );

}


// * * * * * * * * * * * * * * * Member Functions  * * * * * * * * * * * * * //

void Foam::deviceDiagonalPreconditioner::precondition
(
    deviceField<scalar>& wA,
    const deviceField<scalar>& rA,
    const direction
) const
{
    const deviceField<scalar>& rDRef = this->rD;

    std::visit
    (
        [
            &rA,
            &rDRef,
            &wA
        ]
        (const auto& exec)
        {
            exec.applyPreconditioner
            (
                rA,
                rDRef,
                wA
            );
        },
        exec_
    );

}

// ************************************************************************* //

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

\*---------------------------------------------------------------------------*/

#include "deviceAINVPreconditioner.H"

// * * * * * * * * * * * * * * Static Data Members * * * * * * * * * * * * * //

namespace Foam
{
    defineTypeNameAndDebug(deviceAINVPreconditioner, 0);

    devicelduMatrix::preconditioner::
        addsymMatrixConstructorToTable<deviceAINVPreconditioner>
        adddeviceAINVPreconditionerAsymMatrixConstructorToTable_;
}

#ifdef have_cuda
Foam::devicelduMatrixExecutor Foam::deviceAINVPreconditioner::exec_ = cudalduMatrixExecutor();
#else
Foam::devicelduMatrixExecutor Foam::deviceAINVPreconditioner::exec_ = cpulduMatrixExecutor();
#endif

// * * * * * * * * * * * * * * * * Constructors  * * * * * * * * * * * * * * //

Foam::deviceAINVPreconditioner::deviceAINVPreconditioner
(
    const devicelduMatrix::solver& sol,
    const dictionary& controlDict
)
:
    devicelduMatrix::preconditioner(sol),
    rD_(sol.matrix().diag().size()),
    alpha_(1.0),
    beta_(1.0)
{
    controlDict.readIfPresent("alpha", alpha_);
    controlDict.readIfPresent("beta", beta_);

    const deviceField<scalar>& diag = sol.matrix().diag();
    rD_ = 1.0/diag;
}


// * * * * * * * * * * * * * * * Member Functions  * * * * * * * * * * * * * //

void Foam::deviceAINVPreconditioner::precondition
(
    deviceField<scalar>& wA,
    const deviceField<scalar>& rA,
    const direction
) const
{
    const devicelduMatrix& matrix = solver_.matrix();

    tmp<deviceField<scalar>> twATmp = tmp<deviceField<scalar>>::New(wA.size(), Zero);
    deviceField<scalar>& wATmp = twATmp.ref();
    const deviceField<scalar>& rD = rD_;

    wA = (rA*rD)();

    std::visit
    (
        [
            &matrix,
            &wA,
            &wATmp
        ]
        (const auto& exec)
        {
            exec.computeAmulOffDiag
            (
                matrix,
                wA,
                wATmp
            );
        },
        exec_
    ); // wATmp = (upper+lower)*wA

    wA = (((rA*alpha_)() - (wATmp*beta_)())()*rD)();
}

// ************************************************************************* //

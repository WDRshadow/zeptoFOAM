/*---------------------------------------------------------------------------*\
-------------------------------------------------------------------------------
    Copyright (C) 2011-2015 OpenFOAM Foundation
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

\*---------------------------------------------------------------------------*/

#include "deviceaDILUPreconditioner.H"

// * * * * * * * * * * * * * * Static Data Members * * * * * * * * * * * * * //

namespace Foam
{
    defineTypeNameAndDebug(deviceaDILUPreconditioner, 0);

    devicelduMatrix::preconditioner::
        addasymMatrixConstructorToTable<deviceaDILUPreconditioner>
        adddeviceaDILUPreconditionerAsymMatrixConstructorToTable_;
}

#ifdef have_cuda
Foam::deviceaDILUPreconditionerExecutor Foam::deviceaDILUPreconditioner::exec_ = cudaaDILUPreconditionerExecutor();
#else
Foam::deviceaDILUPreconditionerExecutor Foam::deviceaDILUPreconditioner::exec_ = cpuaDILUPreconditionerExecutor();
#endif

// * * * * * * * * * * * * * * * * Constructors  * * * * * * * * * * * * * * //

Foam::deviceaDILUPreconditioner::deviceaDILUPreconditioner
(
    const devicelduMatrix::solver& sol,
    const dictionary&
)
:
    devicelduMatrix::preconditioner(sol),
    rD_(sol.matrix().diag().size())
{
    const deviceField<scalar>& diag = sol.matrix().diag();
    rD_ = diag; // std::copy(diag.begin(), diag.end(), rD_.begin());

    calcReciprocalD(rD_, sol.matrix());
}


// * * * * * * * * * * * * * * * Member Functions  * * * * * * * * * * * * * //

void Foam::deviceaDILUPreconditioner::calcReciprocalD
(
    deviceField<scalar>& rD,
    const devicelduMatrix& matrix
)
{

    tmp<deviceField<scalar>> trDTmp = tmp<deviceField<scalar>>::New(rD);
    deviceField<scalar>& rDTmp = trDTmp.ref();

    const deviceList<label>& upperAddr = matrix.mesh().neighbour();
    const deviceList<label>& lowerAddr = matrix.mesh().owner();
    const deviceField<scalar>& upper = matrix.upper();
    const deviceField<scalar>& lower = matrix.lower();

    std::visit
    (
        [
            &upperAddr,
            &lowerAddr,
            &upper,
            &lower,
            &rD,
            &rDTmp
        ]
        (const auto& exec)
        {
            exec.calcReciprocalDExecutor
            (
                upperAddr,
                lowerAddr,
                upper,
                lower,
                rD,
                rDTmp
            );
        },
        exec_
    );

    rD_ = rDTmp;
    rD_.reciprocal();

}


void Foam::deviceaDILUPreconditioner::precondition
(
    deviceField<scalar>& wA,
    const deviceField<scalar>& rA,
    const direction
) const
{
    const deviceList<label>& upperAddr = solver_.matrix().mesh().neighbour();
    const deviceList<label>& lowerAddr = solver_.matrix().mesh().owner();

    const deviceField<scalar>& upper = solver_.matrix().upper();
    const deviceField<scalar>& lower = solver_.matrix().lower();

    const deviceField<scalar>& rD = rD_;

    wA = rD;
    wA *= rA;

    tmp<deviceField<scalar>> twATmp = tmp<deviceField<scalar>>::New(wA);
    deviceField<scalar>& wATmp = twATmp.ref();

    std::visit
    (
        [
            &upperAddr,
            &lowerAddr,
            &lower,
            &wA,
            &rD,
            &wATmp
        ]
        (const auto& exec)
        {
            exec.aDILUPreconditionExecutor
            (
                upperAddr,
                lowerAddr,
                lower,
                wA,
                rD,
                wATmp
            );
        },
        exec_
    );

    wA = wATmp;

    std::visit
    (
        [
            &lowerAddr,
            &upperAddr,
            &upper,
            &wA,
            &rD,
            &wATmp
        ]
        (const auto& exec)
        {
            exec.aDILUPreconditionExecutor
            (
                lowerAddr,
                upperAddr,
                upper,
                wA,
                rD,
                wATmp
            );
        },
        exec_
    );

    wA = wATmp;

}


void Foam::deviceaDILUPreconditioner::preconditionT
(
    deviceField<scalar>& wT,
    const deviceField<scalar>& rT,
    const direction
) const
{
    const deviceList<label>& upperAddr = solver_.matrix().mesh().neighbour();
    const deviceList<label>& lowerAddr = solver_.matrix().mesh().owner();

    const deviceField<scalar>& upper = solver_.matrix().upper();
    const deviceField<scalar>& lower = solver_.matrix().lower();

    const deviceField<scalar>& rD = rD_;

    wT = rD;
    wT *= rT;

    tmp<deviceField<scalar>> twTTmp = tmp<deviceField<scalar>>::New(wT);
    deviceField<scalar>& wTTmp = twTTmp.ref();

    std::visit
    (
        [
            &upperAddr,
            &lowerAddr,
            &upper,
            &wT,
            &rD,
            &wTTmp
        ]
        (const auto& exec)
        {
            exec.aDILUPreconditionExecutor
            (
                upperAddr,
                lowerAddr,
                upper,
                wT,
                rD,
                wTTmp
            );
        },
        exec_
    );

    wT = wTTmp;

    std::visit
    (
        [
            &lowerAddr,
            &upperAddr,
            &lower,
            &wT,
            &rD,
            &wTTmp
        ]
        (const auto& exec)
        {
            exec.aDILUPreconditionExecutor
            (
                lowerAddr,
                upperAddr,
                lower,
                wT,
                rD,
                wTTmp
            );
        },
        exec_
    );

    wT = wTTmp;

}


// ************************************************************************* //

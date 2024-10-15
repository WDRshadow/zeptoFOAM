/*---------------------------------------------------------------------------*-------------------------------------------------------------------------------
    Copyright (C) 2023-2024 CINECA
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

#include "cpukOmegaSSTDDESExecutor.H"

// * * * * * * * * * * * * Public Member Functions * * * * * * * * * * * * * //

void cpuComputeFd
(
    Foam::scalar Cd1,
    Foam::scalar Cd2,
    const Foam::deviceField<Foam::scalar>& r,
    Foam::deviceField<Foam::scalar>& fd
)
{
    for(Foam::label celli=0; celli<r.size(); ++celli)
    {
        fd[celli] = 1. - Foam::tanh(Foam::pow(Cd1*r[celli], Cd2));
    }
}

void Foam::cpukOmegaSSTDDESExecutor::fd
(
    scalar Cd1,
    scalar Cd2,
    const deviceVolScalarField& r,
    deviceVolScalarField& fd
) const
{
    cpuComputeFd
    (
        Cd1,
        Cd2,
        r.internalField(),
        fd.internalField()
    );

    label numPatches = r.boundaryField().numPatches();
    for (label patchi=0; patchi<numPatches; ++patchi)
    {
        cpuComputeFd
        (
            Cd1,
            Cd2,
            r.boundaryField()[patchi],
            fd.boundaryField()[patchi]
        );
    }
}

// * * * * * * * * * * * * * Explicit instantiations  * * * * * * * * * * * //

// ************************************************************************* //


/*---------------------------------------------------------------------------*\
-------------------------------------------------------------------------------
    Copyright (C) 2023-2024 CINECA
    Copyright (C) 2015-2017 OpenFOAM Foundation
    Copyright (C) 2019-2023 OpenCFD Ltd.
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

#include "cpuLVSExecutor.H"

// * * * * * * * * * * * * Public Member Functions * * * * * * * * * * * * * //

void Foam::cpuLVSExecutor::divArgLVS
(
    const deviceField<scalar>& nuEff,
    const deviceField<tensor>& gradU,
    deviceField<tensor>& divArg
) const
{
    const label size = gradU.size();
    for (label i = 0; i < size; ++i)
    {
        divArg[i] = nuEff[i]*dev2(T(gradU[i]));
    }
    return;
}

// * * * * * * * * * * * * * Explicit instantiations  * * * * * * * * * * * //

// ************************************************************************* //

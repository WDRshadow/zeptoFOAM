/*---------------------------------------------------------------------------*\
  =========                 |
  \\      /  F ield         | OpenFOAM: The Open Source CFD Toolbox
   \\    /   O peration     |
    \\  /    A nd           | www.openfoam.com
     \\/     M anipulation  |
-------------------------------------------------------------------------------
    Copyright (C) 2016 OpenFOAM Foundation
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

#include "deviceTransform.H"
#include "deviceField.H"

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //
template<template<class> class deviceField>
void Foam::transform
(
    const deviceField<Foam::tensor>& tt,
    deviceField<Foam::vector>& v
)
{

    for (label tensi = 0; tensi < tt.size(); tensi++)
    {
        v[tensi] = tt[tensi] & v[tensi];
    }
}


// * * * * * * * * * * * *  Explicit instantiations * * * * * * * * * * * *  //

template void Foam::transform
(
    const Foam::cpuField<Foam::tensor>& tt,
    Foam::cpuField<Foam::scalar>& val
);
template void Foam::transform
(
    const Foam::cpuField<Foam::tensor>& tt,
    Foam::cpuField<Foam::vector>& v
);
template void Foam::transform
(
    const Foam::cpuField<Foam::tensor>& tt,
    Foam::cpuField<Foam::tensor>& val
);

// ************************************************************************* //

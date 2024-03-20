/*---------------------------------------------------------------------------*\
  =========                 |
  \\      /  F ield         | OpenFOAM: The Open Source CFD Toolbox
   \\    /   O peration     |
    \\  /    A nd           | www.openfoam.com
     \\/     M anipulation  |
-------------------------------------------------------------------------------
    Copyright (C) 2011-2017 OpenFOAM Foundation
    Copyright (C) 2016-2022 OpenCFD Ltd.
    Copyright (C) 2022-2023 Cineca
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

#ifndef deviceIcoWrappers_H
#define deviceIcoWrappers_H

\*---------------------------------------------------------------------------*/

#include "deviceIcoWrappers.H"
#include "deviceAdjustPhi.H"
#include "deviceConstrainPressure.H"

template<template<class> class deviceField, /*class RhoType,*/ class RAUType, class MRFType>
void Foam::deviceConstrainPressure
(
    deviceVolumeField<scalar>& p,
    // const RhoType& rho,
    const deviceVolumeField<vector>& U,
    const deviceSurfaceField<deviceField, scalar>& phiHbyA,
    const RAUType& rhorAU,
    const MRFType& MRF
)
{
    constrainPressure
    (
        p,
        // rho,
        U,
        phiHbyA,
        rhorAU,
        MRF
    );
}

template<template<class> class deviceField, class RAUType>
void Foam::deviceConstrainPressure
(
    deviceVolumeField<scalar>& p,
    const deviceVolumeField<vector>& U,
    const deviceSurfaceField<deviceField, scalar>& phiHbyA,
    const RAUType& rAU
)
{
    constrainPressure
    (
        p,
        U,
        phiHbyA,
        rAU,
        deviceNullMRF()
    );
}

template<template<class> class deviceField>
bool Foam::deviceAdjustPhi
(
    deviceSurfaceField<deviceField, scalar>& phi,
    const deviceVolumeField<vector>& U,
    deviceVolumeField<scalar>& p
)
{
    return adjustPhi
    (
        phi,
        U,
        p
    );
}

// * * * * * * * * * * * *  Explicit instantiations * * * * * * * * * * * *  //

template void Foam::deviceConstrainPressure
(
    deviceVolumeField<scalar>& p,
    // const RhoType& rho,
    const deviceVolumeField<vector>& U,
    const deviceSurfaceField<deviceField, scalar>& phiHbyA,
    const deviceVolumeField<scalar>& rhorAU,
    const deviceNullMRF& MRF
);

template void Foam::deviceConstrainPressure
(
    deviceVolumeField<scalar>& p,
    const deviceVolumeField<vector>& U,
    const deviceSurfaceField<deviceField, scalar>& phiHbyA,
    const deviceVolumeField<scalar>& rAU
);

template bool Foam::deviceAdjustPhi
(
    deviceSurfaceField<deviceField, scalar>& phi,
    const deviceVolumeField<vector>& U,
    deviceVolumeField<scalar>& p
);

// ************************************************************************* //

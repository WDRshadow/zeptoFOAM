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

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

#include "deviceVolumeField.H"
#include "deviceSurfaceField.H"

#ifndef deviceIcoWrappers_H
#define deviceIcoWrappers_H

namespace Foam
{


template<template<class> class deviceField>
bool deviceAdjustPhi
(
    deviceSurfaceField<deviceField, scalar>& phi,
    const deviceVolumeField<deviceField, vector>& U,
    deviceVolumeField<deviceField, scalar>& p
);

template<template<class> class deviceField, /*class RhoType,*/ class RAUType, class MRFType>
void deviceConstrainPressure
(
    deviceVolumeField<deviceField, scalar>& p,
    // const RhoType& rho,
    const deviceVolumeField<deviceField, vector>& U,
    const deviceSurfaceField<deviceField, scalar>& phiHbyA,
    const RAUType& rhorAU,
    const MRFType& MRF
);

template<template<class> class deviceField, class RAUType>
void deviceConstrainPressure
(
    deviceVolumeField<deviceField, scalar>& p,
    const deviceVolumeField<deviceField, vector>& U,
    const deviceSurfaceField<deviceField, scalar>& phiHbyA,
    const RAUType& rAU
);

} // End namespace Foam

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

#endif

// ************************************************************************* //

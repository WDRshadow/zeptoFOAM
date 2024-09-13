/*---------------------------------------------------------------------------*\
-------------------------------------------------------------------------------
    Copyright (C) 2016 OpenFOAM Foundation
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

#include "deviceIncompressibleTurbulenceModel.H"
#include "deviceTransportModel.H"
#include "addToRunTimeSelectionTable.H"
#include "devicemakeTurbulenceModel.H"
#include "deviceLESModel.H"
#include "deviceRASModel.H"
#include "devicelaminarModel.H"

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

makeDeviceTurbulenceModelTypes
(
    geometricOneField,
    geometricOneField,
    deviceincompressibleTurbulenceModel,
    deviceIncompressibleTurbulenceModel,
    deviceTransportModel
);

#define makedeviceLaminarModel(Type)                                                 \
    makeDeviceTemplatedTurbulenceModel                                               \
    (deviceTransportModeldeviceIncompressibleTurbulenceModel, laminar, Type)

#define makedeviceRASModel(Type)                                                     \
    makeDeviceTemplatedTurbulenceModel                                               \
    (deviceTransportModeldeviceIncompressibleTurbulenceModel, RAS, Type)

#define makedeviceLESModel(Type)                                               \
    makeDeviceTemplatedTurbulenceModel                                         \
    (deviceTransportModeldeviceIncompressibleTurbulenceModel, LES, Type)


// ************************************************************************* //

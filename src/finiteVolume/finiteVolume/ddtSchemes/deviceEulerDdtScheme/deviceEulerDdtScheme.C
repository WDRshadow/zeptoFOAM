/*---------------------------------------------------------------------------* \
  =========                 |
  \\      /  F ield         | OpenFOAM: The Open Source CFD Toolbox
   \\    /   O peration     |
    \\  /    A nd           | www.openfoam.com
     \\/     M anipulation  |
-------------------------------------------------------------------------------
    Copyright (C) 2011-2018 OpenFOAM Foundation
    Copyright (C) 2023 OpenCFD Ltd.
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

#include "deviceSurfaceInterpolate.H"
#include "deviceEulerDdtScheme.H"
#include "deviceFvMatrix.H"
#include "deviceVolumeField.H"
#include "deviceSurfaceField.H"
#include "kernels.H"

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

namespace Foam
{

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

namespace fv
{

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

template<template<class> class deviceField, class Type>
tmp<typename deviceEulerDdtScheme<deviceField, Type>::fluxFieldType>
deviceEulerDdtScheme<deviceField, Type>::fvcDdtPhiCorr
(
    const deviceVolumeField<Type>& U,
    const fluxFieldType& phi
)
{
    scalar rDeltaT = 1.0/mesh().time().deltaT().value();
    fluxFieldType phiCorr
    (
        phi.oldTime() - devicefvc::dotInterpolate(U.mesh().Sf(), U.oldTime())
    );

    tmp<fluxFieldType> tCorr
    (
        new fluxFieldType
        (
            "ddtCorr(" + U.name() + ',' + phi.name() + ')',
            phiCorr*rDeltaT
            *this->fvcDdtPhiCoeff(U.oldTime(), phi.oldTime(), phiCorr)

        )
    );

    // tCorr.ref().setOriented();

    return tCorr;
}


// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

} // End namespace fv

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

} // End namespace Foam


// ************************************************************************* //

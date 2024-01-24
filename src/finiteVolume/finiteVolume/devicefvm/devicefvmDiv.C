/*---------------------------------------------------------------------------*\
  =========                 |
  \\      /  F ield         | OpenFOAM: The Open Source CFD Toolbox
   \\    /   O peration     |
    \\  /    A nd           | www.openfoam.com
     \\/     M anipulation  |
-------------------------------------------------------------------------------
    Copyright (C) 2011-2016 OpenFOAM Foundation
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

#include "devicefvmDiv.H"
#include "fvMesh.H"
#include "deviceFvMatrix.H"
#include "deviceConvectionScheme.H"

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

namespace Foam
{

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

namespace devicefvm
{

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

template<template<class> class deviceField, class Type>
tmp<deviceFvMatrix<deviceField, Type>>
div
(
    const deviceSurfaceField<deviceField, scalar>& flux,
    const deviceVolumeField<deviceField, Type>& vf,
    const word& name
)
{
    return fv::deviceConvectionScheme<deviceField, Type>::New
    (
        vf.mesh().openFoamMesh(),
        flux,
        vf.mesh().openFoamMesh().divScheme(name)
    )().fvmDiv(flux, vf);
}

template<template<class> class deviceField, class Type>
tmp<deviceFvMatrix<deviceField, Type>>
div
(
    const tmp<deviceSurfaceField<deviceField, scalar>>& tflux,
    const deviceVolumeField<deviceField, Type>& vf,
    const word& name
)
{
    tmp<deviceFvMatrix<deviceField, Type>> Div(devicefvm::div(tflux(), vf, name));
    tflux.clear();
    return Div;
}

template<template<class> class deviceField, class Type>
tmp<deviceFvMatrix<deviceField, Type>>
div
(
    const deviceSurfaceField<deviceField, scalar>& flux,
    const deviceVolumeField<deviceField, Type>& vf
)
{
    return devicefvm::div(flux, vf, "div("+flux.name()+','+vf.name()+')');
}

template<template<class> class deviceField, class Type>
tmp<deviceFvMatrix<deviceField, Type>>
div
(
    const tmp<deviceSurfaceField<deviceField, scalar>>& tflux,
    const deviceVolumeField<deviceField, Type>& vf
)
{
    tmp<deviceFvMatrix<deviceField, Type>> Div(devicefvm::div(tflux(), vf));
    tflux.clear();
    return Div;
}


// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

} // End namespace devicefvm

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

} // End namespace Foam

// ************************************************************************* //

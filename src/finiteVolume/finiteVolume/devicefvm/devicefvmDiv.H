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

InNamespace
    Foam::devicefvm

Description
    Calculate the matrix for the divergence of the given field and flux.

SourceFiles
    devicefvmDiv.C

\*---------------------------------------------------------------------------*/

#ifndef devicefvmDiv_H
#define devicefvmDiv_H

#include "deviceVolumeField.H"
#include "deviceSurfaceField.H"
#include "deviceSurfaceInterpolationScheme.H"
#include "deviceFvMatrix.H"

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

namespace Foam
{

/*---------------------------------------------------------------------------*\
                     Namespace devicefvm functions Declaration
\*---------------------------------------------------------------------------*/

namespace devicefvm
{
    template<template<class> class deviceField, class Type>
    tmp<deviceFvMatrix<deviceField, Type>> div
    (
        const deviceSurfaceField<deviceField, scalar>&,
        const deviceVolumeField<deviceField, Type>&,
        const word& name
    );

    template<template<class> class deviceField, class Type>
    tmp<deviceFvMatrix<deviceField, Type>> div
    (
        const tmp<deviceSurfaceField<deviceField, scalar>>&,
        const deviceVolumeField<deviceField, Type>&,
        const word& name
    );

    template<template<class> class deviceField, class Type>
    tmp<deviceFvMatrix<deviceField, Type>> div
    (
        const deviceSurfaceField<deviceField, scalar>&,
        const deviceVolumeField<deviceField, Type>&
    );

    template<template<class> class deviceField, class Type>
    tmp<deviceFvMatrix<deviceField, Type>> div
    (
        const tmp<deviceSurfaceField<deviceField, scalar>>&,
        const deviceVolumeField<deviceField, Type>&
    );
}


// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

} // End namespace Foam

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

#ifdef NoRepository
    #include "devicefvmDiv.C"
#endif

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

#endif

// ************************************************************************* //

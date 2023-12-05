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

#include "deviceVolumeField.H"
#include "volFields.H"
#include "surfaceFields.H"
#include "deviceFvMatrix.H"
#include "deviceLaplacianScheme.H"
#include "tmp.H"
#ifdef have_cuda
#include "cudaField.H"
#else
#include "cpuField.H"
#endif

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

namespace Foam
{

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

namespace devicefvm
{

template<template<class> class deviceField, class Type, class GType>
tmp<deviceFvMatrix<deviceField, Type>>
laplacian
(
    const deviceVolumeField<deviceField, GType>& gamma,
    const deviceVolumeField<deviceField, Type>& vf,
    const word& name
)
{
    return fv::deviceLaplacianScheme<deviceField, Type, GType>::New
    (
        vf.mesh().openFoamMesh(),
        vf.mesh().openFoamMesh().laplacianScheme(name) // rename into vf.deviceMesh().mesh()
    ).ref().fvmLaplacian(gamma, vf);
}

template<template<class> class deviceField, class Type, class GType>
tmp<deviceFvMatrix<deviceField, Type>>
laplacian
(
    const deviceVolumeField<deviceField, GType>& gamma,
    const deviceVolumeField<deviceField, Type>& vf
)
{
    return devicefvm::laplacian<deviceField, Type, GType>
    (
        gamma,
        vf,
        "laplacian(" + gamma.name() + ',' + vf.name() + ')'
    );
}

}

}

// * * * * * * * * * * * *  Explicit Instantation  * * * * * * * * * * * * * //

#define devicefvmLaplacianArgs(deviceField, Type, GType)                                                                \
        const deviceVolumeField<deviceField, GType>& gamma,                                                             \
        const deviceVolumeField<deviceField, Type>& vf

#define makeDevicefvmLaplacian(deviceField, Type, GType)                                                                \
    template Foam::tmp<Foam::deviceFvMatrix<deviceField, Type>> Foam::devicefvm::laplacian<deviceField, Type, GType>    \
    (                                                                                                                   \
        devicefvmLaplacianArgs(deviceField, Type, GType),                                                               \
        const word& name                                                                                                \
    );                                                                                                                  \
    template Foam::tmp<Foam::deviceFvMatrix<deviceField, Type>> Foam::devicefvm::laplacian<deviceField, Type, GType>    \
    (                                                                                                                   \
        devicefvmLaplacianArgs(deviceField, Type, GType)                                                                \
    );

#ifdef have_cuda
makeDevicefvmLaplacian(Foam::cudaField, Foam::scalar, Foam::scalar)
makeDevicefvmLaplacian(Foam::cudaField, Foam::vector, Foam::scalar)
#else
makeDevicefvmLaplacian(Foam::cpuField, Foam::scalar, Foam::scalar)
makeDevicefvmLaplacian(Foam::cpuField, Foam::vector, Foam::scalar)
#endif


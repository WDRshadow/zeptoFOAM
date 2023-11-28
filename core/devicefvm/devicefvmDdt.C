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
#include "deviceFvMatrix.H"
#include "deviceDdtScheme.H"

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

namespace Foam
{

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

namespace devicefvm
{

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

template<template<class> class deviceField, class Type>
tmp<deviceFvMatrix<deviceField, Type>>
ddt
(
    const deviceVolumeField<deviceField, Type>& vf
)
{
    return fv::deviceDdtScheme<deviceField, Type>::New
    (
        vf.mesh().openFoamMesh(),
        vf.mesh().openFoamMesh().ddtScheme("ddt(" + vf.name() + ')')
    ).ref().fvmDdt(vf);
}


// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

} // End namespace devicefvm

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

} // End namespace Foam


// * * * * * * * * * * * *  Explicit Instantation  * * * * * * * * * * * * * //

#define devicefvmDdtArgs(deviceField, Type)                                                                             \
        const deviceVolumeField<deviceField, Type>& vf                                                                  

#define makedevicefvmDdt(deviceField, Type)                                                                             \
    template Foam::tmp<Foam::deviceFvMatrix<deviceField, Type>> Foam::devicefvm::ddt<deviceField, Type>                 \
    (                                                                                                                   \
        devicefvmDdtArgs(deviceField, Type)                                                                             \
    );                                                                                                                  

makedevicefvmDdt(Foam::cpuField, Foam::scalar)
#ifdef have_cuda
makedevicefvmDdt(Foam::cudaField, Foam::scalar)
#endif


// ************************************************************************* //

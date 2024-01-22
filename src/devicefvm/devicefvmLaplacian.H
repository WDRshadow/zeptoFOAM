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
    Calculate the matrix for the laplacian of the field on device.

SourceFiles
    devicefvmLaplacian.C

\*---------------------------------------------------------------------------*/

#ifndef devicefvmLaplacian_H
#define devicefvmLaplacian_H


#include "deviceVolumeField.H"
#include "deviceGeometricField.H"
#include "volFieldsFwd.H"
#include "surfaceFieldsFwd.H"
#include "deviceFvMatrix.H"
#include "zero.H"
#include "one.H"
#include "cpuMemoryPool.H"
#ifdef have_cuda
#include "cudaMemoryPool.H"
#include "cudaField.H"
#else
#include "cpuField.H"
#endif

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

namespace Foam
{

/*---------------------------------------------------------------------------*\
                     Namespace devicefvm functions Declaration
\*---------------------------------------------------------------------------*/

namespace devicefvm
{
    template<template<class> class deviceField, class Type, class GType>
    tmp<deviceFvMatrix<deviceField, Type>>
    laplacian
    (
        const deviceVolumeField<deviceField, GType>& gamma,
        const deviceVolumeField<deviceField, Type>& vf,
        const word& name
    );

    template<template<class> class deviceField, class Type, class GType>
    tmp<deviceFvMatrix<deviceField, Type>>
    laplacian
    (
        const deviceVolumeField<deviceField, GType>& gamma,
        const deviceVolumeField<deviceField, Type>& vf
    );
}

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

} // End namespace Foam

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

#ifdef NoRepository
    #include "devicefvmLaplacian.C"
#endif

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

#endif

// ************************************************************************* //


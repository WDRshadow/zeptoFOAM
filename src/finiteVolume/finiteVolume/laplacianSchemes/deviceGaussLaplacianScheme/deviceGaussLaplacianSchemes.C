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

#include "deviceGaussLaplacianScheme.H"
#include "fvMesh.H"
#ifdef have_cuda
#include "cudaField.H"
#else
#include "cpuField.H"
#endif

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

makedeviceFvLaplacianScheme(deviceGaussLaplacianScheme)

#define declaredeviceFvmLaplacianScalarGamma(deviceField, Type)                             \
                                                                               \
template<template<class> class deviceField, class Type> \
Foam::tmp<Foam::deviceFvMatrix<Foam::deviceField, Foam::Type>>                                    \
Foam::fv::deviceGaussLaplacianScheme<Foam::deviceField, Foam::Type, Foam::scalar>::fvmLaplacian   \
(                                                                              \
    const Foam::deviceSurfaceField<Foam::deviceField, Foam::scalar>& gamma,                                           \
    const Foam::deviceVolumeField<Foam::deviceField, Foam::Type>& vf                             \
)                                                                              \
{                                                                              \
    const fvMesh& mesh = this->mesh();                                         \
                                                                               \
    tmp<deviceFvMatrix<deviceField, Type>> tfvm                                             \
    (                                                                          \
        new deviceFvMatrix<deviceField, Type>                                               \
        (                                                                      \
            vf,                                                                \
            dimensionSet(0, 0, -2, 0, 0)                                       \
        )                                                                      \
    );                                                                         \
                                                                               \
    return tfvm;                                                               \
}


/* template<>                                                                     \
Foam::tmp<Foam::GeometricField<Foam::Type, Foam::fvPatchField, Foam::volMesh>> \
Foam::fv::gaussLaplacianScheme<Foam::Type, Foam::scalar>::fvcLaplacian         \
(                                                                              \
   const GeometricField<scalar, fvsPatchField, surfaceMesh>& gamma,            \
   const GeometricField<Type, fvPatchField, volMesh>& vf                       \
)                                                                              \
{                                                                              \
   const fvMesh& mesh = this->mesh();                                          \
                                                                               \
   tmp<GeometricField<Type, fvPatchField, volMesh>> tLaplacian                 \
   (                                                                           \
       fvc::div(gamma*this->tsnGradScheme_().snGrad(vf)*mesh.magSf())          \
   );                                                                          \
                                                                               \
   tLaplacian.ref().rename                                                     \
   (                                                                           \
       "laplacian(" + gamma.name() + ',' + vf.name() + ')'                     \
   );                                                                          \
                                                                               \
   return tLaplacian;                                                          \
} */


/* declaredeviceFvmLaplacianScalarGamma(cpuField, scalar);
declaredeviceFvmLaplacianScalarGamma(vector);
declaredeviceFvmLaplacianScalarGamma(sphericalTensor);
declaredeviceFvmLaplacianScalarGamma(symmTensor);
declaredeviceFvmLaplacianScalarGamma(tensor); */


// ************************************************************************* //

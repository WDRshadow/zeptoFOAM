/*---------------------------------------------------------------------------*\
  =========                 |
  \\      /  F ield         | OpenFOAM: The Open Source CFD Toolbox
   \\    /   O peration     |
    \\  /    A nd           | www.openfoam.com
     \\/     M anipulation  |
-------------------------------------------------------------------------------
    Copyright (C) 2011 OpenFOAM Foundation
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

Description
    Forward declarations of deviceFvMatrix specializations.

\*---------------------------------------------------------------------------*/

#ifndef Foam_deviceFvMatricesFwd_H
#define Foam_deviceFvMatricesFwd_H

#include "fieldTypes.H"
#ifdef have_cuda
#include "cudaField.H"
#else
#include "cpuField.H"
#endif

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

namespace Foam
{

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

template<template<class> class deviceField, class Type> class deviceFvMatrix;

#ifndef have_cuda
typedef deviceFvMatrix<cpuField, scalar> cpuFvScalarMatrix;
typedef deviceFvMatrix<cpuField, vector> cpuFvVectorMatrix;
typedef deviceFvMatrix<cpuField, sphericalTensor> cpuFvSphericalTensorMatrix;
typedef deviceFvMatrix<cpuField, symmTensor> cpuFvSymmTensorMatrix;
typedef deviceFvMatrix<cpuField, tensor> cpuFvTensorMatrix;
#else
typedef deviceFvMatrix<cudaField, scalar> cudaFvScalarMatrix;
typedef deviceFvMatrix<cudaField, vector> cudaFvVectorMatrix;
typedef deviceFvMatrix<cudaField, sphericalTensor> cudaFvSphericalTensorMatrix;
typedef deviceFvMatrix<cudaField, symmTensor> cudaFvSymmTensorMatrix;
typedef deviceFvMatrix<cudaField, tensor> cudaFvTensorMatrix;
#endif

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

} // End namespace Foam

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

#endif

// ************************************************************************* //

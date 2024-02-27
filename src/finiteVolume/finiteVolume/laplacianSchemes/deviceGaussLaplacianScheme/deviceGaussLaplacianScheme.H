/*---------------------------------------------------------------------------*\
  =========                 |
  \\      /  F ield         | OpenFOAM: The Open Source CFD Toolbox
   \\    /   O peration     |
    \\  /    A nd           | www.openfoam.com
     \\/     M anipulation  |
-------------------------------------------------------------------------------
    Copyright (C) 2011-2016 OpenFOAM Foundation
    Copyright (C) 2019 OpenCFD Ltd.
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

Class
    Foam::fv::deviceGaussLaplacianScheme

Group
    grpdeviceFvLaplacianSchemes

Description
    Basic second-order laplacian using face-gradients and Gauss' theorem.

SourceFiles
    deviceGaussLaplacianScheme.C

\*---------------------------------------------------------------------------*/

#ifndef deviceGaussLaplacianScheme_H
#define deviceGaussLaplacianScheme_H

#include "deviceLaplacianScheme.H"
#include "deviceVolumeField.H"

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

namespace Foam
{

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

namespace fv
{

/*---------------------------------------------------------------------------*\
                       Class deviceGaussLaplacianScheme Declaration
\*---------------------------------------------------------------------------*/

template<template<class> class deviceField, class Type, class GType>
class deviceGaussLaplacianScheme
:
    public fv::deviceLaplacianScheme<deviceField, Type, GType>
{
    // Private Member Functions

        //- No copy construct
        deviceGaussLaplacianScheme(const deviceGaussLaplacianScheme&) = delete;

        //- No copy assignment
        void operator=(const deviceGaussLaplacianScheme&) = delete;

public:

    //- Runtime type information
    TypeName("Gauss");


    // Constructors

        //- Construct null
        deviceGaussLaplacianScheme(const fvMesh& mesh)
        :
            deviceLaplacianScheme<deviceField, Type, GType>(mesh)
        {}

        //- Construct from Istream
        deviceGaussLaplacianScheme(const fvMesh& mesh, Istream& is)
        :
            deviceLaplacianScheme<deviceField, Type, GType>(mesh, is)
        {}

        //- Construct from mesh, interpolation and snGradScheme schemes
        /* deviceGaussLaplacianScheme
        (
            const fvMesh& mesh,
            const tmp<surfaceInterpolationScheme<GType>>& igs,
            const tmp<snGradScheme<Type>>& sngs
        )
        :
            deviceLaplacianScheme<Type, GType>(mesh, igs, sngs)
        {} */


    //- Destructor
    virtual ~deviceGaussLaplacianScheme() = default;


    // Member Functions

        tmp<deviceFvMatrix<deviceField, Type>> fvmLaplacianUncorrected
        (
            const deviceSurfaceField<deviceField, GType>& gamma,
            const deviceSurfaceField<deviceField, GType>& deltaCoeffs,
            const deviceVolumeField<deviceField, Type>&  vf
        );

        tmp<deviceSurfaceField<deviceField, Type>> gammaSnGradCorr
        (
            const deviceSurfaceField<deviceField, vector>& SfGammaCorr,
            const deviceVolumeField<deviceField, Type>& vf
        );

        /* static tmp<fvMatrix<Type>> fvmLaplacianUncorrected
        (
            const surfaceScalarField& gammaMagSf,
            const surfaceScalarField& deltaCoeffs,
            const GeometricField<Type, fvPatchField, volMesh>&
        ); */

        /* tmp<GeometricField<Type, fvPatchField, volMesh>> fvcLaplacian
        (
            const GeometricField<Type, fvPatchField, volMesh>&
        ); */

        tmp<deviceFvMatrix<deviceField, Type>> fvmLaplacian
        (
            const deviceSurfaceField<deviceField, GType>& gamma,
            const deviceVolumeField<deviceField, Type>& vf
        );

        /* tmp<GeometricField<Type, fvPatchField, volMesh>> fvcLaplacian
        (
            const GeometricField<GType, fvsPatchField, surfaceMesh>&,
            const GeometricField<Type, fvPatchField, volMesh>&
        ); */
};


// Use macros to emulate partial-specialisation of the Laplacian functions
// for scalar diffusivity gamma

#define definedeviceFvmLaplacianScalarGamma(deviceField, Type)                                                \
                                                                                                              \
template<>                                                                                                    \
tmp<deviceFvMatrix<deviceField, Type>> deviceGaussLaplacianScheme<deviceField, Type, scalar>::fvmLaplacian    \
(                                                                                                             \
    const deviceSurfaceField<deviceField, scalar>& gamma,                                                     \
    const deviceVolumeField<deviceField, Type>& vf                                                            \
);

/* template<>                                                                   \
tmp<GeometricField<Type, fvPatchField, volMesh>>                              \
deviceGaussLaplacianScheme<deviceField, Type, scalar>::fvcLaplacian           \
(                                                                             \
   const GeometricField<scalar, fvsPatchField, surfaceMesh>&,                 \
   const GeometricField<Type, fvPatchField, volMesh>&                         \
); */


/* definedeviceFvmLaplacianScalarGamma(cpuField, scalar);
defineFvmLaplacianScalarGamma(vector);
defineFvmLaplacianScalarGamma(sphericalTensor);
defineFvmLaplacianScalarGamma(symmTensor);
defineFvmLaplacianScalarGamma(tensor); */


// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

} // End namespace fv

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

} // End namespace Foam

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

#ifdef NoRepository
    #include "deviceGaussLaplacianScheme.C"
#endif

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

#endif

// ************************************************************************* //

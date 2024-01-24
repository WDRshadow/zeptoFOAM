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

Class
    Foam::fv::deviceGaussConvectionScheme

Group
    grpFvConvectionSchemes

Description
    Basic second-order convection using face-gradients and Gauss' theorem.

SourceFiles
    deviceGaussConvectionScheme.C

\*---------------------------------------------------------------------------*/

#ifndef deviceGaussConvectionScheme_H
#define deviceGaussConvectionScheme_H

#include "deviceConvectionScheme.H"
#include "deviceSurfaceInterpolationScheme.H"


// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

namespace Foam
{

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

namespace fv
{

/*---------------------------------------------------------------------------*\
                       Class deviceGaussConvectionScheme Declaration
\*---------------------------------------------------------------------------*/

template<template<class> class deviceField, class Type>
class deviceGaussConvectionScheme
:
    public fv::deviceConvectionScheme<deviceField, Type>
{
    // Private data

        tmp<deviceSurfaceInterpolationScheme<deviceField, Type>> tinterpScheme_;


    // Private Member Functions

        //- No copy construct
        deviceGaussConvectionScheme(const deviceGaussConvectionScheme&) = delete;

        //- No copy assignment
        void operator=(const deviceGaussConvectionScheme&) = delete;


public:

    //- Runtime type information
    TypeName("Gauss");


    // Constructors

        //- Construct from flux and interpolation scheme
        deviceGaussConvectionScheme
        (
            const fvMesh& mesh,
            const deviceSurfaceField<deviceField, scalar>& faceFlux,
            const tmp<deviceSurfaceInterpolationScheme<deviceField, Type>>& scheme
        )
        :
            deviceConvectionScheme<deviceField, Type>(mesh, faceFlux),
            tinterpScheme_(scheme)
        {}

        //- Construct from flux and Istream
        deviceGaussConvectionScheme
        (
            const fvMesh& mesh,
            const deviceSurfaceField<deviceField, scalar>& faceFlux,
            Istream& is
        )
        :
            deviceConvectionScheme<deviceField, Type>(mesh, faceFlux),
            tinterpScheme_
            (
                deviceSurfaceInterpolationScheme<deviceField, Type>::New(mesh, faceFlux, is)
            )
        {}


    // Member Functions

        const deviceSurfaceInterpolationScheme<deviceField, Type>& interpScheme() const;

        tmp<deviceSurfaceField<deviceField, Type>> interpolate
        (
            const deviceSurfaceField<deviceField, scalar>&,
            const deviceVolumeField<deviceField, Type>&
        ) const;

        tmp<deviceSurfaceField<deviceField, Type>> flux
        (
            const deviceSurfaceField<deviceField, scalar>&,
            const deviceVolumeField<deviceField, Type>&
        ) const;

        tmp<deviceFvMatrix<deviceField, Type>> fvmDiv
        (
            const deviceSurfaceField<deviceField, scalar>&,
            const deviceVolumeField<deviceField, Type>&
        ) const;

        // tmp<GeometricField<Type, fvPatchField, volMesh>> fvcDiv
        // (
        //    const surfaceScalarField&,
        //    const GeometricField<Type, fvPatchField, volMesh>&
        // ) const;
};


// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

} // End namespace fv

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

} // End namespace Foam

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

#ifdef NoRepository
    #include "deviceGaussConvectionScheme.C"
#endif

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

#endif

// ************************************************************************* //

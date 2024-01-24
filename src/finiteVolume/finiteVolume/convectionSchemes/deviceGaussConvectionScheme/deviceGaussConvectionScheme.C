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

#include "deviceGaussConvectionScheme.H"
#include "devicefvcSurfaceIntegrate.H"
#include "deviceFvMatrix.H"

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

namespace Foam
{

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

namespace fv
{

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

template<template<class> class deviceField, class Type>
const deviceSurfaceInterpolationScheme<deviceField, Type>&
deviceGaussConvectionScheme<deviceField, Type>::interpScheme() const
{
    return tinterpScheme_();
}


template<template<class> class deviceField, class Type>
tmp<deviceSurfaceField<deviceField, Type>>
deviceGaussConvectionScheme<deviceField, Type>::interpolate
(
    const deviceSurfaceField<deviceField, scalar>&,
    const deviceVolumeField<deviceField, Type>& vf
) const
{
    return tinterpScheme_().interpolate(vf);
}


template<template<class> class deviceField, class Type>
tmp<deviceSurfaceField<deviceField, Type>>
deviceGaussConvectionScheme<deviceField, Type>::flux
(
    const deviceSurfaceField<deviceField, scalar>& faceFlux,
    const deviceVolumeField<deviceField, Type>& vf
) const
{
    tmp<deviceSurfaceField<deviceField, Type>> sf
    (
        new deviceSurfaceField<deviceField, Type>
        (
            "test",
            vf.mesh()
        )
    );
    return sf;

    // return faceFlux*interpolate(faceFlux, vf);
}


template<template<class> class deviceField, class Type>
tmp<deviceFvMatrix<deviceField, Type>>
deviceGaussConvectionScheme<deviceField, Type>::fvmDiv
(
    const deviceSurfaceField<deviceField, scalar>& faceFlux,
    const deviceVolumeField<deviceField, Type>& vf
) const
{
    Info << "Foam::fv::deviceGaussConvectionScheme<deviceField, Type>::fvmDiv" << nl;

    // tmp<surfaceScalarField> tweights = tinterpScheme_().weights(vf);
    // const surfaceScalarField& weights = tweights();

    tmp<deviceFvMatrix<deviceField, Type>> tfvm
    (
        new deviceFvMatrix<deviceField, Type>
        (
            vf
        )
    );
    deviceFvMatrix<deviceField, Type>& fvm = tfvm.ref();

    /* fvm.lower() = -weights.primitiveField()*faceFlux.primitiveField();
    fvm.upper() = fvm.lower() + faceFlux.primitiveField();
    fvm.negSumDiag();

    forAll(vf.boundaryField(), patchi)
    {
        const fvPatchField<Type>& psf = vf.boundaryField()[patchi];
        const fvsPatchScalarField& patchFlux = faceFlux.boundaryField()[patchi];
        const fvsPatchScalarField& pw = weights.boundaryField()[patchi];

        fvm.internalCoeffs()[patchi] = patchFlux*psf.valueInternalCoeffs(pw);
        fvm.boundaryCoeffs()[patchi] = -patchFlux*psf.valueBoundaryCoeffs(pw);
    }

    if (tinterpScheme_().corrected())
    {
        fvm += fvc::surfaceIntegrate(faceFlux*tinterpScheme_().correction(vf));
    } */

    return tfvm;
}


/* template<class Type>
tmp<GeometricField<Type, fvPatchField, volMesh>>
gaussConvectionScheme<Type>::fvcDiv
(
    const surfaceScalarField& faceFlux,
    const GeometricField<Type, fvPatchField, volMesh>& vf
) const
{
    tmp<GeometricField<Type, fvPatchField, volMesh>> tConvection
    (
        fvc::surfaceIntegrate(flux(faceFlux, vf))
    );

    tConvection.ref().rename
    (
        "convection(" + faceFlux.name() + ',' + vf.name() + ')'
    );

    return tConvection;
} */


// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

} // End namespace fv

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

} // End namespace Foam

// ************************************************************************* //

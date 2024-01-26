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
tmp<deviceFvMatrix<deviceField, Type>>
deviceGaussConvectionScheme<deviceField, Type>::fvmDiv
(
    const deviceSurfaceField<deviceField, scalar>& faceFlux,
    const deviceVolumeField<deviceField, Type>& vf
) const
{
    Info << "Foam::fv::deviceGaussConvectionScheme<deviceField, Type>::fvmDiv" << nl;

    tmp<deviceSurfaceField<deviceField, scalar>> tweights = tinterpScheme_().weights(vf);
    const deviceSurfaceField<deviceField, scalar>& weights = tweights();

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
    } */

    if (tinterpScheme_().corrected())
    {
        // fvm += fvc::surfaceIntegrate(faceFlux*tinterpScheme_().correction(vf));
    }

    return tfvm;
}


// * * * * * * * * * * * *  Explicit instantiations * * * * * * * * * * * *  //

#define makefvmGaussDiv(Type)                                               \
template tmp<deviceFvMatrix<cudaField, Type>>                               \
deviceGaussConvectionScheme<cudaField, Type>::fvmDiv                        \
(                                                                           \
    const deviceSurfaceField<cudaField, scalar>& faceFlux,                  \
    const deviceVolumeField<cudaField, Type>& vf                            \
) const;

makefvmGaussDiv(scalar)
makefvmGaussDiv(vector)
makefvmGaussDiv(cuda)

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

} // End namespace fv

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

} // End namespace Foam

// ************************************************************************* //

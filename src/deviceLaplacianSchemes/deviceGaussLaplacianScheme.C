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
#include "deviceSurfaceInterpolate.H"
#include "deviceFvMatrix.H"
#include "devicefvcDiv.H"
#include "devicefvcGrad.H"

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

namespace Foam
{

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

namespace fv
{

// * * * * * * * * * * * *  Public Member Functions * * * * * * * * * * * *  //

template<template<class> class deviceField, class Type, class GType>
tmp<deviceSurfaceField<deviceField, Type>>
deviceGaussLaplacianScheme<deviceField, Type, GType>::gammaSnGradCorr
(
    const deviceField<vector>& SfGammaCorr,
    const deviceVolumeField<deviceField, Type>& vf
)
{
    tmp<deviceSurfaceField<deviceField, Type>> tgammaSnGradCorr
    (
        new deviceSurfaceField<deviceField, Type>
        (
            "gammaSnGradCorr("+vf.name()+')',
            vf.mesh()
        )
    );

    Info << pTraits<typename Foam::innerProduct<Foam::vector, Foam::vector>::type >::nComponents << nl;

    // tgammaSnGradCorr.ref().oriented() = SfGammaCorr.oriented();

    for (direction cmpt = 0; cmpt < pTraits<Type>::nComponents; cmpt++)
    {
        tgammaSnGradCorr.ref().replace
        (
            cmpt,
            // devicefvc::dotInterpolate<deviceField, typename Foam::outerProduct<vector, scalar>::type>
            devicefvc::dotInterpolate
            (
                SfGammaCorr,
                devicefvc::grad(vf.component(cmpt)).ref()
            )
        );
    }

    return tgammaSnGradCorr;
}


template<template<class> class deviceField, class Type, class GType>
tmp<deviceFvMatrix<deviceField, Type>>
deviceGaussLaplacianScheme<deviceField, Type, GType>::fvmLaplacian
(
    const deviceSurfaceField<deviceField, GType>& gamma,
    const deviceVolumeField<deviceField, Type>&  vf
)
{
    Info << "Foam::fv::deviceGaussLaplacianScheme<deviceField, Type, GType>::fvmLaplacian" << nl;

    /*const surfaceVectorField Sn(mesh.Sf()/mesh.magSf());

    const surfaceVectorField SfGamma(mesh.Sf() & gamma);
    const GeometricField<scalar, fvsPatchField, surfaceMesh> SfGammaSn
    (
        SfGamma & Sn
    );
    const surfaceVectorField SfGammaCorr(SfGamma - SfGammaSn*Sn);*/

    tmp<deviceFvMatrix<deviceField, Type>> tfvm = fvmLaplacianUncorrected
    (
        gamma,
        vf
    );
    deviceFvMatrix<deviceField, Type>& fvm = tfvm.ref();

    // TODO:: substitute Sf with SfGammaCorr
    if (this->tsnGradScheme_().corrected()) // TEMP: Bypass gradient computation if uncorrected
    tmp<deviceSurfaceField<deviceField, Type>> tfaceFluxCorrection
        = gammaSnGradCorr(vf.mesh().Sf(), vf);

    if (this->tsnGradScheme_().corrected())
    {
        devicefvc::div(devicefvc::dotInterpolate<deviceField, Type>(vf.mesh().Sf(), vf));
        Info << "Missing correction implementation" << nl;
    }

    return tfvm;
}

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

} // End namespace fv

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

} // End namespace Foam


// ************************************************************************* //

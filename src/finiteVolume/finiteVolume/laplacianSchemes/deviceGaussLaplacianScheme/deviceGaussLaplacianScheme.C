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
    const deviceSurfaceField<deviceField, vector>& SfGammaCorr,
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

    // tgammaSnGradCorr.ref().oriented() = SfGammaCorr.oriented();

    for (direction cmpt = 0; cmpt < pTraits<Type>::nComponents; cmpt++)
    {
        tgammaSnGradCorr.ref().replace
        (
            cmpt,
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

    const deviceSurfaceField<deviceField, vector> Sn
    (
        vf.mesh().Sf()/vf.mesh().magSf()
    );

    /* const deviceSurfaceField<deviceField, vector> SfGamma
    (
        vf.mesh().Sf() & gamma
    ); */

    /* const  deviceSurfaceField<deviceField, scalar> SfGammaSn
    (
        SfGamma & Sn
    ); */

    const deviceSurfaceField<deviceField, vector> SfGammaCorr
    (
        "SfGammaCorr",
        vf.mesh(),
        Zero
    );
    /* (
        SfGamma - SfGammaSn*Sn
    ); */

    tmp<deviceFvMatrix<deviceField, Type>> tfvm = fvmLaplacianUncorrected
    (
        gamma,
        this->tsnGradScheme_().deltaCoeffs(vf),
        vf
    );
    deviceFvMatrix<deviceField, Type>& fvm = tfvm.ref();

    // TODO:: substitute Sf with SfGammaCorr
    tmp<deviceSurfaceField<deviceField, Type>> tfaceFluxCorrection
        = gammaSnGradCorr(SfGammaCorr, vf);

    if (this->tsnGradScheme_().corrected())
    {
        tfaceFluxCorrection.ref() +=
            this->tsnGradScheme_().correction(vf).ref(); // SfGammaSn*

    }

    fvm.source() -= devicefvc::div(tfaceFluxCorrection())().internalField()*vf.mesh().V();

    return tfvm;
}

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

} // End namespace fv

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

} // End namespace Foam


// ************************************************************************* //

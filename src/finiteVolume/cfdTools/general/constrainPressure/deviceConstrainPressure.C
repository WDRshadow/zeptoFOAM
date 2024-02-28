/*---------------------------------------------------------------------------*\
  =========                 |
  \\      /  F ield         | OpenFOAM: The Open Source CFD Toolbox
   \\    /   O peration     |
    \\  /    A nd           | www.openfoam.com
     \\/     M anipulation  |
-------------------------------------------------------------------------------
    Copyright (C) 2016 OpenFOAM Foundation
    Copyright (C) 2021 OpenCFD Ltd.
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

#include "deviceConstrainPressure.H"
// #include "volFields.H"
// #include "surfaceFields.H"
// #include "geometricOneField.H"
// #include "updateableSnGrad.H"

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

template<template<class> class deviceField, /*class RhoType,*/ class RAUType, class MRFType>
void Foam::constrainPressure
(
    deviceVolumeField<deviceField, scalar>& p,
    // const RhoType& rho,
    const deviceVolumeField<deviceField, vector>& U,
    const deviceSurfaceField<deviceField, scalar>& phiHbyA,
    const RAUType& rhorAU,
    const MRFType& MRF
)
{
    // TODO: The correction is needed for the following BC: 
    // prghPermeableAlphaTotalPressureFvPatchScalarField.H
    // fixedFluxPressureFvPatchScalarField.H

    /* const fvMesh& mesh = p.mesh();

    volScalarField::Boundary& pBf = p.boundaryFieldRef();

    const volVectorField::Boundary& UBf = U.boundaryField();
    const surfaceScalarField::Boundary& phiHbyABf =
        phiHbyA.boundaryField();
    const typename RAUType::Boundary& rhorAUBf = rhorAU.boundaryField();
    const surfaceVectorField::Boundary& SfBf = mesh.Sf().boundaryField();
    const surfaceScalarField::Boundary& magSfBf =
        mesh.magSf().boundaryField();

    forAll(pBf, patchi)
    {
        typedef updateablePatchTypes::updateableSnGrad snGradType;
        const auto* snGradPtr = isA<snGradType>(pBf[patchi]);

        if (snGradPtr)
        {
            const_cast<snGradType&>(*snGradPtr).updateSnGrad
            (
                (
                    phiHbyABf[patchi]
                  - rho.boundaryField()[patchi]
                   *MRF.relative(SfBf[patchi] & UBf[patchi], patchi)
                )
               /(magSfBf[patchi]*rhorAUBf[patchi])
            );
        }
    } */
}


/* template<template<class> class deviceField, class RAUType>
void Foam::constrainPressure
(
    deviceVolumeField<deviceField, scalar>& p,
    const deviceVolumeField<deviceField, scalar>& rho,
    const deviceVolumeField<deviceField, vector>& U,
    const deviceSurfaceField<deviceField, scalar>& phiHbyA,
    const RAUType& rAU
)
{
    constrainPressure(p, rho, U, phiHbyA, rAU, NullMRF());
} */


/* template<template<class> class deviceField, class RAUType, class MRFType>
void Foam::constrainPressure
(
    deviceVolumeField<deviceField, scalar>& p,
    const deviceVolumeField<deviceField, vector>& U,
    const deviceSurfaceField<deviceField, scalar>& phiHbyA,
    const RAUType& rAU,
    const MRFType& MRF
)
{
    constrainPressure(p, deviceGeometricOneField(), U, phiHbyA, rAU, MRF);
} */


template<template<class> class deviceField, class RAUType>
void Foam::constrainPressure
(
    deviceVolumeField<deviceField, scalar>& p,
    const deviceVolumeField<deviceField, vector>& U,
    const deviceSurfaceField<deviceField, scalar>& phiHbyA,
    const RAUType& rAU
)
{
    constrainPressure(p, U, phiHbyA, rAU, deviceNullMRF());
}

// * * * * * * * * * * * *  Explicit instantiations * * * * * * * * * * * *  //

#ifdef have_cuda
template void Foam::constrainPressure
(
    deviceVolumeField<cudaField, scalar>& p,
    // const RhoType& rho,
    const deviceVolumeField<cudaField, vector>& U,
    const deviceSurfaceField<cudaField, scalar>& phiHbyA,
    const deviceVolumeField<cudaField, scalar>& rhorAU,
    const deviceNullMRF& MRF
);

template void Foam::constrainPressure
(
    deviceVolumeField<cudaField, scalar>& p,
    const deviceVolumeField<cudaField, vector>& U,
    const deviceSurfaceField<cudaField, scalar>& phiHbyA,
    const deviceVolumeField<cudaField, scalar>& rAU
);
#else
template void Foam::constrainPressure
(
    deviceVolumeField<cpuField, scalar>& p,
    // const RhoType& rho,
    const deviceVolumeField<cpuField, vector>& U,
    const deviceSurfaceField<cpuField, scalar>& phiHbyA,
    const deviceVolumeField<cpuField, scalar>& rhorAU,
    const deviceNullMRF& MRF
);

template void Foam::constrainPressure
(
    deviceVolumeField<cpuField, scalar>& p,
    const deviceVolumeField<cpuField, vector>& U,
    const deviceSurfaceField<cpuField, scalar>& phiHbyA,
    const deviceVolumeField<cpuField, scalar>& rAU
);
#endif

// ************************************************************************* //

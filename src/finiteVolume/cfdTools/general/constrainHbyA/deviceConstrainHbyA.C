/*---------------------------------------------------------------------------*\
  =========                 |
  \\      /  F ield         | OpenFOAM: The Open Source CFD Toolbox
   \\    /   O peration     |
    \\  /    A nd           | www.openfoam.com
     \\/     M anipulation  |
-------------------------------------------------------------------------------
    Copyright (C) 2016 OpenFOAM Foundation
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

#include "deviceConstrainHbyA.H"
#include "deviceVolumeField.H"
// #include "fixedFluxExtrapolatedPressureFvPatchScalarField.H"

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //


template<template<class> class deviceField>
Foam::tmp<Foam::deviceVolumeField<deviceField, Foam::vector>> Foam::constrainHbyA
(
    const tmp<deviceVolumeField<deviceField, Foam::vector>>& tHbyA,
    const deviceVolumeField<deviceField, Foam::vector>& U,
    const deviceVolumeField<deviceField, Foam::scalar>& p
)
{
    tmp<deviceVolumeField<deviceField,vector>> tHbyANew;

    if (tHbyA.movable())
    {
        tHbyANew = tHbyA;
        tHbyANew.ref().rename("HbyA");
    }
    else
    {
        // Clone and use given name
        tHbyANew.reset(new deviceVolumeField<deviceField,vector>("HbyA", tHbyA));
    }

    const label numPatches = U.mesh().boundaryMesh().size();
    for(label patchi=0; patchi<numPatches; ++patchi)
    {
        devicePatchField<deviceField, vector>& HbyAbf = tHbyANew.ref().boundaryField()[patchi];
        if
        (
           !U.boundaryField()[patchi].assignable()
        // TODO: this BC has not still been implemented
        // && !isA<fixedFluxExtrapolatedPressureFvPatchScalarField>
        //    (
        //        p.boundaryField()[patchi]
        //    )
        )
        {
            HbyAbf = U.boundaryField()[patchi];
        }
    }

    return tHbyANew;
}


// * * * * * * * * * * * *  Explicit instantiations * * * * * * * * * * * *  //

#ifdef have_cuda
template Foam::tmp<Foam::deviceVolumeField<Foam::cudaField, Foam::vector>> Foam::constrainHbyA
(
    const tmp<deviceVolumeField<Foam::cudaField, Foam::vector>>& tHbyA,
    const deviceVolumeField<Foam::cudaField, Foam::vector>& U,
    const deviceVolumeField<Foam::cudaField, Foam::scalar>& p
);
#else
template Foam::tmp<Foam::deviceVolumeField<Foam::cpuField, Foam::vector>> Foam::constrainHbyA
(
    const tmp<deviceVolumeField<Foam::cpuField, Foam::vector>>& tHbyA,
    const deviceVolumeField<Foam::cpuField, Foam::vector>& U,
    const deviceVolumeField<Foam::cpuField, Foam::scalar>& p
);
#endif

// ************************************************************************* //

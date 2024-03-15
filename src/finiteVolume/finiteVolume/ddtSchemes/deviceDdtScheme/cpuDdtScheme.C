/*---------------------------------------------------------------------------*\
  =========                 |
  \\      /  F ield         | OpenFOAM: The Open Source CFD Toolbox
   \\    /   O peration     |
    \\  /    A nd           | www.openfoam.com
     \\/     M anipulation  |
-------------------------------------------------------------------------------
    Copyright (C) 2011-2017 OpenFOAM Foundation
    Copyright (C) 2016-2022 OpenCFD Ltd.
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

\*---------------------------------------------------------------------------*/

#include "cpuField.H"
#include "deviceDdtScheme.H"
#include "deviceSurfaceField.H"
#include "deviceVolumeField.H"

// * * * * * * * * * * * *  Public Member Functions * * * * * * * * * * * *  //

namespace Foam
{

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

namespace fv
{

template<template<class> class deviceField, class Type>
tmp<deviceSurfaceField<deviceField, scalar>> deviceDdtScheme<deviceField, Type>::fvcDdtPhiCoeff
(
    const deviceVolumeField<deviceField, Type>& U,
    const typename deviceDdtScheme<deviceField, Type>::fluxFieldType& phi,
    const typename deviceDdtScheme<deviceField, Type>::fluxFieldType& phiCorr
)
{
    if (fv::debug)
    {
        InfoInFunction << "Using standard version" << endl;
    }

    tmp<deviceSurfaceField<deviceField, scalar>> tddtCouplingCoeff
    (
        new deviceSurfaceField<deviceField, scalar>
        (
            "ddtCouplingCoeff",
            U.mesh(),
            scalar(1)
        )
    );

    deviceSurfaceField<deviceField, scalar>& ddtCouplingCoeff = tddtCouplingCoeff.ref();

    if (ddtPhiCoeff_ < 0)
    {
        // Internal field
        for (label celli = 0; celli < phi.mesh().nCells(); ++celli)
        {
            ddtCouplingCoeff.internalField()[celli] -= min
            (
                mag(phiCorr.internalField()[celli])
                /(mag(phi.internalField()[celli]) + SMALL),
                scalar(1)
            );
        }

        // Patch fields
        for (label patchi = 0; patchi < phi.boundaryField().numPatches(); ++patchi)
        {
            for (label facei = 0; facei < phi.boundaryField()[patchi].size(); ++facei)
            {
                ddtCouplingCoeff.boundaryField()[patchi][facei] -= min
                (
                    mag(phiCorr.boundaryField()[patchi][facei])
                    /(mag(phi.boundaryField()[patchi][facei]) + SMALL),
                    scalar(1)
                );
            }
        }
    }
    else
    {
        // Internal field
        for (label celli = 0; celli < phi.mesh().nCells(); ++celli)
        {
            ddtCouplingCoeff.internalField()[celli] -= ddtPhiCoeff_;
        }

        // Patch fields
        for (label patchi = 0; patchi < phi.boundaryField().numPatches(); ++patchi)
        {
            for (label facei = 0; facei < phi.boundaryField()[patchi].size(); ++facei)
            {
                ddtCouplingCoeff.boundaryField()[patchi][facei] -= ddtPhiCoeff_;
            }
        }
    }

    for(label patchi = 0; patchi < U.boundaryField().numPatches(); ++patchi)
    {
        if
        (
            U.boundaryField()[patchi].fixesValue()
         || isA<cyclicAMIFvPatch>(U.mesh().openFoamMesh().boundary()[patchi])
        )
        {
            ddtCouplingCoeff.boundaryField()[patchi] = 0.0;
        }
    }

    /* if (debug > 1)
    {
        InfoInFunction
            << "ddtCouplingCoeff mean max min = "
            << gAverage(ddtCouplingCoeff.primitiveField())
            << " " << gMax(ddtCouplingCoeff.primitiveField())
            << " " << gMin(ddtCouplingCoeff.primitiveField())
            << endl;
    } */

    return tddtCouplingCoeff;
}

// * * * * * * * * * * * *  Explicit instantiations * * * * * * * * * * * *  //

#include "deviceDdtSchemes.C"

makedeviceDdtScheme(cpuField);

} // End namespace fv

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

} // End namespace Foam

// ************************************************************************* //

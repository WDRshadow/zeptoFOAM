/*---------------------------------------------------------------------------*\
  =========                 |
  \\      /  F ield         | OpenFOAM: The Open Source CFD Toolbox
   \\    /   O peration     |
    \\  /    A nd           | www.openfoam.com
     \\/     M anipulation  |
-------------------------------------------------------------------------------
    Copyright (C) 2013-2016 OpenFOAM Foundation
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

#include "deviceIncompressibleTurbulenceModel.H"

// * * * * * * * * * * * * * * * * Constructors  * * * * * * * * * * * * * * //

template<class TransportModel>
Foam::deviceIncompressibleTurbulenceModel<TransportModel>::
deviceIncompressibleTurbulenceModel
(
    const word& type,
    const geometricOneField& alpha,
    const geometricOneField& rho,
    const deviceVolVectorField& U,
    const deviceSurfaceScalarField& alphaRhoPhi,
    const deviceSurfaceScalarField& phi,
    const TransportModel& transport,
    const word& propertiesName
)
:
    deviceTurbulenceModel
    <
        geometricOneField,
        geometricOneField,
        deviceincompressibleTurbulenceModel,
        TransportModel
    >
    (
        alpha,
        rho,
        U,
        alphaRhoPhi,
        phi,
        transport,
        propertiesName
    )
{}


// * * * * * * * * * * * * * * * * * Selectors * * * * * * * * * * * * * * * //

template<class TransportModel>
Foam::autoPtr<Foam::deviceIncompressibleTurbulenceModel<TransportModel>>
Foam::deviceIncompressibleTurbulenceModel<TransportModel>::New
(
    const deviceVolVectorField& U,
    const deviceSurfaceScalarField& phi,
    const TransportModel& transport,
    const word& propertiesName
)
{
    return autoPtr<deviceIncompressibleTurbulenceModel>
    (
        static_cast<deviceIncompressibleTurbulenceModel*>(
        deviceTurbulenceModel
        <
            geometricOneField,
            geometricOneField,
            deviceincompressibleTurbulenceModel,
            TransportModel
        >::New
        (
            geometricOneField(),
            geometricOneField(),
            U,
            phi,
            phi,
            transport,
            propertiesName
        ).ptr())
    );
}


// * * * * * * * * * * * * * * * Member Functions  * * * * * * * * * * * * * //

//template<class TransportModel>
//Foam::tmp<Foam::volSymmTensorField>
//Foam::IncompressibleTurbulenceModel<TransportModel>::devReff() const
//{
//    return devRhoReff();
//}
//
//
//template<class TransportModel>
//Foam::tmp<Foam::volSymmTensorField>
//Foam::IncompressibleTurbulenceModel<TransportModel>::devReff
//(
//    const volVectorField& U
//) const
//{
//    return devRhoReff(U);
//}


template<class TransportModel>
Foam::tmp<Foam::deviceFvVectorMatrix>
Foam::deviceIncompressibleTurbulenceModel<TransportModel>::divDevReff
(
    deviceVolVectorField& U
) const
{
    return divDevRhoReff(U);
}


//template<class TransportModel>
//Foam::tmp<Foam::volSymmTensorField>
//Foam::IncompressibleTurbulenceModel<TransportModel>::devRhoReff() const
//{
//    NotImplemented;
//
//    return devReff();
//}
//
//
//template<class TransportModel>
//Foam::tmp<Foam::volSymmTensorField>
//Foam::IncompressibleTurbulenceModel<TransportModel>::devRhoReff
//(
//    const volVectorField& U
//) const
//{
//    NotImplemented;
//
//    return nullptr;
//}


template<class TransportModel>
Foam::tmp<Foam::deviceFvVectorMatrix>
Foam::deviceIncompressibleTurbulenceModel<TransportModel>::divDevRhoReff
(
    deviceVolVectorField& U
) const
{
    NotImplemented;

    return divDevReff(U);
}


template<class TransportModel>
Foam::tmp<Foam::deviceFvVectorMatrix>
Foam::deviceIncompressibleTurbulenceModel<TransportModel>::divDevRhoReff
(
    const deviceVolScalarField& rho,
    deviceVolVectorField& U
) const
{
    NotImplemented;

    return divDevReff(U);
}


// ************************************************************************* //

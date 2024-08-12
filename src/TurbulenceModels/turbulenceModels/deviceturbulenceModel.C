/*---------------------------------------------------------------------------*\
  =========                 |
  \\      /  F ield         | OpenFOAM: The Open Source CFD Toolbox
   \\    /   O peration     |
    \\  /    A nd           | www.openfoam.com
     \\/     M anipulation  |
-------------------------------------------------------------------------------
    Copyright (C) 2011-2017 OpenFOAM Foundation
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

#include "deviceturbulenceModel.H"
#include "deviceGeometricField.H"
#include "nearWallDist.H"
//#include "volFields.H"
//#include "surfaceFields.H"
//#include "wallFvPatch.H"

// * * * * * * * * * * * * * * Static Data Members * * * * * * * * * * * * * //

namespace Foam
{
    defineTypeNameAndDebug(deviceturbulenceModel, 0);
}

const Foam::word Foam::deviceturbulenceModel::propertiesName("deviceturbulenceProperties");


// * * * * * * * * * * * * * * * * Constructors  * * * * * * * * * * * * * * //

Foam::deviceturbulenceModel::deviceturbulenceModel
(
    const deviceVolVectorField& U,
    const deviceSurfaceScalarField& alphaRhoPhi,
    const deviceSurfaceScalarField& phi,
    const word& propertiesName
)
:
    IOdictionary
    (
        IOobject
        (
            IOobject::groupName(propertiesName, alphaRhoPhi.geometricField().group()),
            U.geometricField().time().constant(),
            U.geometricField().db(),
            IOobject::MUST_READ_IF_MODIFIED,
            IOobject::NO_WRITE
        )
    ),

    runTime_(U.geometricField().time()),
    mesh_(U.mesh()),

    U_(U),
    alphaRhoPhi_(alphaRhoPhi),
    phi_(phi),
    y_(U.mesh().boundaryMesh().size())
{
    nearWallDist yFoam = nearWallDist(U.mesh().openFoamMesh());
    for(int patchi=0; patchi<U.mesh().boundaryMesh().size(); ++patchi)
    {
        y_[patchi] = tmp<deviceField<scalar>>::New(yFoam[patchi].size(), yFoam[patchi].cdata());
    }
}


// * * * * * * * * * * * * * * * Member Functions  * * * * * * * * * * * * * //

Foam::tmp<Foam::deviceSurfaceScalarField> Foam::deviceturbulenceModel::phi() const
{
    return phi_;
}


bool Foam::deviceturbulenceModel::read()
{
    return regIOobject::read();
}


void Foam::deviceturbulenceModel::validate()
{}


void Foam::deviceturbulenceModel::correct()
{
    //if (mesh_.changing())
    //{
    //    y_.correct();
    //}
}


// ************************************************************************* //

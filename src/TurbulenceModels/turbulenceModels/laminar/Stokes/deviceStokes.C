/*---------------------------------------------------------------------------*\
  =========                 |
  \\      /  F ield         | OpenFOAM: The Open Source CFD Toolbox
   \\    /   O peration     |
    \\  /    A nd           | www.openfoam.com
     \\/     M anipulation  |
-------------------------------------------------------------------------------
    Copyright (C) 2013-2017 OpenFOAM Foundation
    Copyright (C) 2020-2021 OpenCFD Ltd.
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

#include "deviceStokes.H"
#include "volFields.H"
#include "surfaceFields.H"
#include "fvcGrad.H"
#include "fvcDiv.H"
#include "fvmLaplacian.H"

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

namespace Foam
{
namespace laminarModels
{

// * * * * * * * * * * * * * * * * Constructors  * * * * * * * * * * * * * * //

template<class BasicTurbulenceModel>
deviceStokes<BasicTurbulenceModel>::deviceStokes
(
    const alphaField& alpha,
    const rhoField& rho,
    const deviceVolVectorField& U,
    const deviceSurfaceScalarField& alphaRhoPhi,
    const deviceSurfaceScalarField& phi,
    const transportModel& transport,
    const word& propertiesName
)
:
    devicelinearViscousStress<devicelaminarModel<BasicTurbulenceModel>>
    (
        typeName,
        alpha,
        rho,
        U,
        alphaRhoPhi,
        phi,
        transport,
        propertiesName
    )
{}


// * * * * * * * * * * * * * * * Member Functions  * * * * * * * * * * * * * //

template<class BasicTurbulenceModel>
const dictionary&
deviceStokes<BasicTurbulenceModel>::coeffDict() const
{
    return dictionary::null;
}


template<class BasicTurbulenceModel>
bool deviceStokes<BasicTurbulenceModel>::read()
{
    return true;
}


template<class BasicTurbulenceModel>
tmp<deviceVolScalarField>
deviceStokes<BasicTurbulenceModel>::nut() const
{
    return tmp<deviceVolScalarField>::New
    (
            IOobject::groupName("nut", this->alphaRhoPhi_.geometricField().group()),
        this->mesh_,
        Zero
    );
}


template<class BasicTurbulenceModel>
tmp<deviceScalarField>
deviceStokes<BasicTurbulenceModel>::nut
(
    const label patchi
) const
{
    return tmp<deviceScalarField>
    (
        new deviceScalarField(this->mesh_.openFoamMesh().boundary()[patchi].size(), Zero)
    );
}


template<class BasicTurbulenceModel>
tmp<deviceVolScalarField>
deviceStokes<BasicTurbulenceModel>::nuEff() const
{
    return tmp<deviceVolScalarField>
    (
        new deviceVolScalarField
        (
            IOobject::groupName("nuEff", this->alphaRhoPhi_.geometricField().group()), this->nu()
        )
    );
}


template<class BasicTurbulenceModel>
tmp<deviceScalarField>
deviceStokes<BasicTurbulenceModel>::nuEff
(
    const label patchi
) const
{
    return this->nu(patchi);
}


template<class BasicTurbulenceModel>
void deviceStokes<BasicTurbulenceModel>::correct()
{
    devicelaminarModel<BasicTurbulenceModel>::correct();
}


// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

} // End namespace laminarModels
} // End namespace Foam

// ************************************************************************* //

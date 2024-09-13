/*---------------------------------------------------------------------------*\
  =========                 |
  \\      /  F ield         | OpenFOAM: The Open Source CFD Toolbox
   \\    /   O peration     |
    \\  /    A nd           | www.openfoam.com
     \\/     M anipulation  |
-------------------------------------------------------------------------------
    Copyright (C) 2013-2017 OpenFOAM Foundation
    Copyright (C) 2023 OpenCFD Ltd.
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

#include "deviceeddyViscosity.H"

#include "devicefvc.H"
#include "devicefvm.H"

// * * * * * * * * * * * * * * * * Constructors  * * * * * * * * * * * * * * //

template<class BasicTurbulenceModel>
Foam::deviceeddyViscosity<BasicTurbulenceModel>::deviceeddyViscosity
(
    const word& type,
    const alphaField& alpha,
    const rhoField& rho,
    const deviceVolVectorField& U,
    const deviceSurfaceScalarField& alphaRhoPhi,
    const deviceSurfaceScalarField& phi,
    const transportModel& transport,
    const word& propertiesName
)
:
    devicelinearViscousStress<BasicTurbulenceModel>
    (
        type,
        alpha,
        rho,
        U,
        alphaRhoPhi,
        phi,
        transport,
        propertiesName
    ),
    nutFoam_
    (
        IOobject
        (
            IOobject::groupName("nut", alphaRhoPhi.geometricField().group()),
            this->mesh_.openFoamMesh().time().timeName(),
            this->mesh_.openFoamMesh(),
            IOobject::MUST_READ,
            IOobject::AUTO_WRITE
        ),
        this->mesh_.openFoamMesh()
    ),
    nut_
    (
        //IOobject
        //(
        //    IOobject::groupName("nut", alphaRhoPhi.group()),
        //    this->runTime_.timeName(),
        //    this->mesh_,
        //    IOobject::MUST_READ,
        //    IOobject::AUTO_WRITE
        //),
        IOobject::groupName("nut", alphaRhoPhi.geometricField().group()),
        this->mesh_,
        nutFoam_
    )
{}


// * * * * * * * * * * * * * * * Member Functions  * * * * * * * * * * * * * //

template<class BasicTurbulenceModel>
bool Foam::deviceeddyViscosity<BasicTurbulenceModel>::read()
{
    return BasicTurbulenceModel::read();
}


//template<class BasicTurbulenceModel>
//Foam::tmp<Foam::volSymmTensorField>
//Foam::deviceeddyViscosity<BasicTurbulenceModel>::R() const
//{
//    NotImplemented;
//    tmp<volScalarField> tk(k());
//
//    // Get list of patchField type names from k
//    wordList patchFieldTypes(tk().boundaryField().types());
//
//    // For k patchField types which do not have an equivalent for symmTensor
//    // set to calculated
//    forAll(patchFieldTypes, i)
//    {
//        if
//        (
//           !fvPatchField<symmTensor>::patchConstructorTablePtr_
//                ->found(patchFieldTypes[i])
//        )
//        {
//            patchFieldTypes[i] = fvPatchFieldBase::calculatedType();
//        }
//    }
//
//    return tmp<volSymmTensorField>
//    (
//        new volSymmTensorField
//        (
//            IOobject
//            (
//                IOobject::groupName("R", this->alphaRhoPhi_.group()),
//                this->runTime_.timeName(),
//                this->mesh_,
//                IOobject::NO_READ,
//                IOobject::NO_WRITE,
//                IOobject::NO_REGISTER
//            ),
//            ((2.0/3.0)*I)*tk() - (nut_)*devTwoSymm(fvc::grad(this->U_)),
//            patchFieldTypes
//        )
//    );
//}


template<class BasicTurbulenceModel>
void Foam::deviceeddyViscosity<BasicTurbulenceModel>::validate()
{
    correctNut();
}


template<class BasicTurbulenceModel>
void Foam::deviceeddyViscosity<BasicTurbulenceModel>::correct()
{
    BasicTurbulenceModel::correct();
}


// ************************************************************************* //

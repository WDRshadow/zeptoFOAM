/*---------------------------------------------------------------------------*\
-------------------------------------------------------------------------------
    Copyright (C) 2016-2017 OpenFOAM Foundation
    Copyright (C) 2019-2021 OpenCFD Ltd.
    Copyright (C) 2023-2024 Cineca
-------------------------------------------------------------------------------
License
    This file is part of zeptoFOAM.

    zeptoFOAM is free software: you can redistribute it and/or modify
    it under the terms of the GNU General Public License as published by
    the Free Software Foundation, either version 3 of the License, or
    (at your option) any later version.

    zeptoFOAM is distributed in the hope that it will be useful, but
    WITHOUT ANY WARRANTY; without even the implied warranty of MERCHANTABILITY
    or FITNESS FOR A PARTICULAR PURPOSE.  See the GNU General Public License
    for more details.

    You should have received a copy of the GNU General Public License
    along with zeptoFOAM.
    If not, see <http://www.gnu.org/licenses/>.

\*---------------------------------------------------------------------------*/

#include "devicelaminarModel.H"

#include "deviceStokes.H"

// * * * * * * * * * * * * * Protected Member Functions  * * * * * * * * * * //

template<class BasicTurbulenceModel>
void Foam::devicelaminarModel<BasicTurbulenceModel>::printCoeffs(const word& type)
{
    if (printCoeffs_)
    {
        Info<< coeffDict_.dictName() << coeffDict_ << endl;
    }
}


// * * * * * * * * * * * * * * * * Constructors  * * * * * * * * * * * * * * //

template<class BasicTurbulenceModel>
Foam::devicelaminarModel<BasicTurbulenceModel>::devicelaminarModel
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
    BasicTurbulenceModel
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

    laminarDict_(this->subOrEmptyDict("laminar")),
    printCoeffs_(laminarDict_.getOrDefault<Switch>("printCoeffs", false)),
    coeffDict_(laminarDict_.optionalSubDict(type + "Coeffs"))
{
    // Force the construction of the mesh deltaCoeffs which may be needed
    // for the construction of the derived models and BCs
    this->mesh_.deltaCoeffs();
}


// * * * * * * * * * * * * * * * * Selectors * * * * * * * * * * * * * * * * //

template<class BasicTurbulenceModel>
Foam::autoPtr<Foam::devicelaminarModel<BasicTurbulenceModel>>
Foam::devicelaminarModel<BasicTurbulenceModel>::New
(
    const alphaField& alpha,
    const rhoField& rho,
    const deviceVolVectorField& U,
    const deviceSurfaceScalarField& alphaRhoPhi,
    const deviceSurfaceScalarField& phi,
    const transportModel& transport,
    const word& propertiesName
)
{
    const IOdictionary modelDict
    (
        IOobject
        (
            IOobject::groupName(propertiesName, alphaRhoPhi.geometricField().group()),
            U.geometricField().time().constant(),
            U.geometricField().db(),
            IOobject::MUST_READ,
            IOobject::NO_WRITE,
            IOobject::NO_REGISTER
        )
    );

    const dictionary* dictptr = modelDict.findDict("laminar");

    if (dictptr)
    {
        const dictionary& dict = *dictptr;

        const word modelType
        (
            // laminarModel -> model (after v2006)
            dict.getCompat<word>("model", {{"laminarModel", -2006}})
        );

        Info<< "Selecting laminar stress model " << modelType << endl;

        auto* ctorPtr = dictionaryConstructorTable(modelType);

        if (!ctorPtr)
        {
            FatalIOErrorInLookup
            (
                dict,
                "laminar model",
                modelType,
                *dictionaryConstructorTablePtr_
            ) << exit(FatalIOError);
        }

        return autoPtr<devicelaminarModel>
        (
            ctorPtr
            (
                alpha,
                rho,
                U,
                alphaRhoPhi,
                phi,
                transport, propertiesName)
        );
    }
    else
    {
        Info<< "Selecting laminar stress model "
            << laminarModels::deviceStokes<BasicTurbulenceModel>::typeName << endl;

        return autoPtr<devicelaminarModel>
        (
            new laminarModels::deviceStokes<BasicTurbulenceModel>
            (
                alpha,
                rho,
                U,
                alphaRhoPhi,
                phi,
                transport,
                propertiesName
            )
        );
    }
}


// * * * * * * * * * * * * * * * Member Functions  * * * * * * * * * * * * * //

template<class BasicTurbulenceModel>
bool Foam::devicelaminarModel<BasicTurbulenceModel>::read()
{
    if (BasicTurbulenceModel::read())
    {
        laminarDict_ <<= this->subDict("laminar");

        coeffDict_ <<= laminarDict_.optionalSubDict(type() + "Coeffs");

        return true;
    }

    return false;
}


template<class BasicTurbulenceModel>
Foam::tmp<Foam::deviceVolScalarField>
Foam::devicelaminarModel<BasicTurbulenceModel>::nut() const
{
    return tmp<deviceVolScalarField>::New
    (
        IOobject::groupName("nut", this->alphaRhoPhi_.geometricField().group()),
        this->mesh_,
        Zero
    );
}


template<class BasicTurbulenceModel>
Foam::tmp<Foam::deviceScalarField>
Foam::devicelaminarModel<BasicTurbulenceModel>::nut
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
Foam::tmp<Foam::deviceVolScalarField>
Foam::devicelaminarModel<BasicTurbulenceModel>::nuEff() const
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
Foam::tmp<Foam::deviceScalarField>
Foam::devicelaminarModel<BasicTurbulenceModel>::nuEff
(
    const label patchi
) const
{
    return this->nu(patchi);
}


template<class BasicTurbulenceModel>
Foam::tmp<Foam::deviceVolScalarField>
Foam::devicelaminarModel<BasicTurbulenceModel>::k() const
{
    return tmp<deviceVolScalarField>::New
    (
        IOobject::groupName("k", this->alphaRhoPhi_.geometricField().group()),
        this->mesh_,
        Zero
    );
}


template<class BasicTurbulenceModel>
Foam::tmp<Foam::deviceVolScalarField>
Foam::devicelaminarModel<BasicTurbulenceModel>::epsilon() const
{
    return tmp<deviceVolScalarField>::New
    (
        IOobject::groupName("epsilon", this->alphaRhoPhi_.geometricField().group()),
        this->mesh_,
        Zero
    );
}


template<class BasicTurbulenceModel>
Foam::tmp<Foam::deviceVolScalarField>
Foam::devicelaminarModel<BasicTurbulenceModel>::omega() const
{
    return tmp<deviceVolScalarField>::New
    (
        IOobject::groupName("omega", this->alphaRhoPhi_.geometricField().group()),
        this->mesh_,
        Zero
    );
}


template<class BasicTurbulenceModel>
Foam::tmp<Foam::deviceScalarField>
Foam::devicelaminarModel<BasicTurbulenceModel>::G() const
{
    return tmp<deviceScalarField>::New(this->mesh_.nCells(), 0.0);
}


//template<class BasicTurbulenceModel>
//Foam::tmp<Foam::volSymmTensorField>
//Foam::laminarModel<BasicTurbulenceModel>::R() const
//{
//    return tmp<volSymmTensorField>::New
//    (
//        IOobject
//        (
//            IOobject::groupName("R", this->alphaRhoPhi_.group()),
//            this->runTime_.timeName(),
//            this->mesh_,
//            IOobject::NO_READ,
//            IOobject::NO_WRITE,
//            IOobject::NO_REGISTER
//        ),
//        this->mesh_,
//        dimensionedSymmTensor(sqr(this->U_.dimensions()), Zero)
//    );
//}
//

template<class BasicTurbulenceModel>
void Foam::devicelaminarModel<BasicTurbulenceModel>::correct()
{
    BasicTurbulenceModel::correct();
}


// ************************************************************************* //

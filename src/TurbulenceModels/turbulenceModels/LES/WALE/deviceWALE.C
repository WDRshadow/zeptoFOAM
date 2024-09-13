/*---------------------------------------------------------------------------*\
  =========                 |
  \\      /  F ield         | OpenFOAM: The Open Source CFD Toolbox
   \\    /   O peration     |
    \\  /    A nd           | www.openfoam.com
     \\/     M anipulation  |
-------------------------------------------------------------------------------
    Copyright (C) 2015-2017 OpenFOAM Foundation
    Copyright (C) 2019-2023 OpenCFD Ltd.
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

#include "deviceWALE.H"
#include "devicefvc.H"
#include "fvOptions.H"

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //
#ifdef have_cuda
template <>
Foam::deviceWALEExecutor Foam::LESModels::deviceWALE<Foam::deviceIncompressibleTurbulenceModel<Foam::deviceTransportModel>>::exec_ = cudaWALEExecutor();
#else
template <>
Foam::deviceWALEExecutor Foam::LESModels::deviceWALE<Foam::deviceIncompressibleTurbulenceModel<Foam::deviceTransportModel>>::exec_ = cpuWALEExecutor();
#endif

namespace Foam
{
namespace LESModels
{

// * * * * * * * * * * * * Protected Member Functions  * * * * * * * * * * * //

template<class BasicTurbulenceModel>
tmp<deviceVolTensorField> deviceWALE<BasicTurbulenceModel>::Sd
(
    const deviceVolTensorField& gradU
) const
{
    tmp<deviceVolTensorField> sdVf(new deviceVolTensorField("sd", gradU.mesh(), tensor()));

    const deviceTensorField& igradU = gradU.internalField();
    deviceTensorField& isdVf = sdVf.ref().internalField();

    std::visit
    (
        [
            &igradU,
            &isdVf
        ]
        (const auto& exec)
        {
            exec.SdWALE
            (
                igradU,
                isdVf
            );
        },
        exec_
    );

    label numPatches = sdVf().boundaryField().numPatches();
    for (label patchi = 0; patchi < numPatches; ++patchi)
    {
        const deviceTensorField& pgradU = gradU.boundaryField()[patchi];
        deviceTensorField& psdVf = sdVf.ref().boundaryField()[patchi];

        std::visit
        (
            [
                &pgradU,
                &psdVf
            ]
            (const auto& exec)
            {
                exec.SdWALE
                (
                    pgradU,
                    psdVf
                );
            },
            exec_
        );

    }

    return sdVf;
//    return devSymm(gradU & gradU);
}


template<class BasicTurbulenceModel>
tmp<deviceVolScalarField> deviceWALE<BasicTurbulenceModel>::k
(
    const deviceVolTensorField& gradU
) const
{
    const scalar Ck = this->Ck_.value();
    const scalar Cw = this->Cw_.value();
    const deviceVolScalarField& delta = this->delta();
    const tmp<deviceVolTensorField> sdVf(this->Sd(gradU));
    tmp<deviceVolScalarField> kRet(new deviceVolScalarField("kRet", gradU.mesh(), 0.0));

    tmp<deviceVolScalarField> magSqrSdVf(new deviceVolScalarField("magSqrSd", gradU.mesh(), 0.0));
    tmp<deviceVolScalarField> magSqrSymmGU(new deviceVolScalarField("magSqrSymmGU", gradU.mesh(), 0.0));

    const deviceTensorField& igradU = gradU.internalField();
    const deviceTensorField isdVf = sdVf().internalField();
    deviceField<scalar>& imagSqrSdVf = magSqrSdVf.ref().internalField();
    deviceField<scalar>& imagSqrSymmGU = magSqrSymmGU.ref().internalField();

    std::visit
    (
        [
            &igradU,
            &isdVf,
            &imagSqrSdVf,
            &imagSqrSymmGU
        ]
        (const auto& exec)
        {
            exec.magSqrGUWALE
            (
                igradU,
                isdVf,
                imagSqrSdVf,
                imagSqrSymmGU
            );
        },
        exec_
    );

    const label numPatches = sdVf().boundaryField().numPatches();
    for (label patchi = 0; patchi < numPatches; patchi++)
    {
        const deviceTensorField& pgradU = gradU.boundaryField()[patchi];
        const deviceTensorField psdVf = sdVf().boundaryField()[patchi];
        deviceField<scalar>& pmagSqrSdVf = magSqrSdVf.ref().boundaryField()[patchi];
        deviceField<scalar>& pmagSqrSymmGU = magSqrSymmGU.ref().boundaryField()[patchi];

        std::visit
        (
            [
                &pgradU,
                &psdVf,
                &pmagSqrSdVf,
                &pmagSqrSymmGU
            ]
            (const auto& exec)
            {
                exec.magSqrGUWALE
                (
                    pgradU,
                    psdVf,
                    pmagSqrSdVf,
                    pmagSqrSymmGU
                );
            },
            exec_
        );

    }

    const deviceScalarField& idelta = delta.internalField();
    deviceScalarField& ikRet = kRet.ref().internalField();

    std::visit
    (
        [
            Ck,
            Cw,
            &idelta,
            &imagSqrSdVf,
            &imagSqrSymmGU,
            &ikRet
        ]
        (const auto& exec)
        {
            exec.kRetWALE
            (
                Ck,
                Cw,
                idelta,
                imagSqrSdVf,
                imagSqrSymmGU,
                ikRet
            );
        },
        exec_
    );

    for (label patchi = 0; patchi < numPatches; patchi++)
    {

        const deviceScalarField& pdelta = delta.boundaryField()[patchi];
        const deviceScalarField& pmagSqrSdVf = magSqrSdVf.ref().boundaryField()[patchi];
        const deviceScalarField& pmagSqrSymmGU = magSqrSymmGU.ref().boundaryField()[patchi];
        deviceScalarField& pkRet = kRet.ref().boundaryField()[patchi];

        std::visit
        (
            [
                Ck,
                Cw,
                &pdelta,
                &pmagSqrSdVf,
                &pmagSqrSymmGU,
                &pkRet
            ]
            (const auto& exec)
            {
                exec.kRetWALE
                (
                    Ck,
                    Cw,
                    pdelta,
                    pmagSqrSdVf,
                    pmagSqrSymmGU,
                    pkRet
                );
            },
            exec_
        );

    }

    return kRet;
    //deviceVolScalarField magSqrSd(magSqr(Sd(gradU)));

    //return tmp<volScalarField>
    //(
    //    new volScalarField
    //    (
    //        IOobject
    //        (
    //            IOobject::groupName("k", this->alphaRhoPhi_.group()),
    //            this->runTime_.timeName(),
    //            this->mesh_
    //        ),
    //        sqr(sqr(Cw_)*this->delta()/Ck_)*
    //        (
    //            pow3(magSqrSd)
    //           /(
    //               sqr
    //               (
    //                   pow(magSqr(symm(gradU)), 5.0/2.0)
    //                 + pow(magSqrSd, 5.0/4.0)
    //               )
    //             + dimensionedScalar
    //               (
    //                   "SMALL",
    //                   dimensionSet(0, 0, -10, 0, 0),
    //                   SMALL
    //               )
    //           )
    //        )
    //    )
    //);
}


template<class BasicTurbulenceModel>
void deviceWALE<BasicTurbulenceModel>::correctNut()
{
    //this->nut_ = Ck_*this->delta()*sqrt(this->k(fvc::grad(this->U_)));

    const scalar Ck = this->Ck_.value();
    const deviceVolScalarField& delta = this->delta();
    const tmp<deviceVolScalarField> k(this->k(devicefvc::grad(this->U_)));
    // this->nut_ = Ck_*this->delta()*sqrt(this->k(fvc::grad(this->U_)));
    deviceVolScalarField& nut = this->nut_;

    const deviceField<scalar>& idelta = delta.internalField();
    const deviceField<scalar>& ik = k().internalField();
    deviceField<scalar>& inut = nut.internalField();

    std::visit
    (
        [
            Ck,
            &idelta,
            &ik,
            &inut
        ]
        (const auto& exec)
        {
            exec.correctNut
            (
                Ck,
                idelta,
                ik,
                inut
            );
        },
        exec_
    );

    /* const label numPatches = k().boundaryField().numPatches();
    for (label patchi = 0; patchi < numPatches; ++patchi)
    {
        const deviceField<scalar>& pdelta = delta.boundaryField()[patchi];
        const deviceField<scalar>& pk = k().boundaryField()[patchi];
        deviceField<scalar>& pnut = nut.boundaryField()[patchi];

        std::visit
        (
            [
                Ck,
                &pdelta,
                &pk,
                &pnut
            ]
            (const auto& exec)
            {
                exec.correctNut
                (
                    Ck,
                    pdelta,
                    pk,
                    pnut
                );
            },
            exec_
        );

    } */

    this->nut_.correctBoundaryConditions();
    //fv::options::New(this->mesh_).correct(this->nut_);

    BasicTurbulenceModel::correctNut();
}


// * * * * * * * * * * * * * * * * Constructors  * * * * * * * * * * * * * * //

template<class BasicTurbulenceModel>
deviceWALE<BasicTurbulenceModel>::deviceWALE
(
    const alphaField& alpha,
    const rhoField& rho,
    const deviceVolVectorField& U,
    const deviceSurfaceScalarField& alphaRhoPhi,
    const deviceSurfaceScalarField& phi,
    const transportModel& transport,
    const word& propertiesName,
    const word& type
)
:
    deviceLESeddyViscosity<BasicTurbulenceModel>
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

    Ck_
    (
        dimensioned<scalar>::getOrAddToDict
        (
            "Ck",
            this->coeffDict_,
            0.094
        )
    ),

    Cw_
    (
        dimensioned<scalar>::getOrAddToDict
        (
            "Cw",
            this->coeffDict_,
            0.325
        )
    )
{
    if (type == typeName)
    {
        this->printCoeffs(type);
    }
}


// * * * * * * * * * * * * * * * Member Functions  * * * * * * * * * * * * * //

template<class BasicTurbulenceModel>
bool deviceWALE<BasicTurbulenceModel>::read()
{
    if (deviceLESeddyViscosity<BasicTurbulenceModel>::read())
    {
        Ck_.readIfPresent(this->coeffDict());
        Cw_.readIfPresent(this->coeffDict());

        return true;
    }

    return false;
}


template<class BasicTurbulenceModel>
void deviceWALE<BasicTurbulenceModel>::correct()
{
    if (!this->turbulence_)
    {
        return;
    }

    deviceLESeddyViscosity<BasicTurbulenceModel>::correct();
    correctNut();
}


// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

} // End namespace LESModels
} // End namespace Foam

// ************************************************************************* //

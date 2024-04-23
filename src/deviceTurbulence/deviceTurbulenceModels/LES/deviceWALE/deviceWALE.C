/*---------------------------------------------------------------------------*\
  =========                 |
  \\      /  F ield         | OpenFOAM: The Open Source CFD Toolbox
   \\    /   O peration     |
    \\  /    A nd           | www.openfoam.com
     \\/     M anipulation  |
-------------------------------------------------------------------------------
    Copyright (C) 2011-2016 OpenFOAM Foundation
    Copyright (C) 2017-2022 OpenCFD Ltd.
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

#include "devicefvm.H"
#include "devicefvc.H"
#include "deviceTransform.H"
#include "singlePhaseTransportModel.H"

typedef typename Foam::TurbulenceModel
        <
            Foam::geometricOneField,
            Foam::geometricOneField,
            Foam::incompressibleTurbulenceModel,
            Foam::singlePhaseTransportModel
        > origTurbModel;
typedef typename Foam::LESModels::WALE<Foam::LESModel<origTurbModel>> origWALE;

#ifdef have_cuda
Foam::deviceWALEExecutor Foam::deviceWALE::exec_ = cudaWALEExecutor();
#else
Foam::deviceWALEExecutor Foam::deviceWALE::exec_ = cpuWALEExecutor();
#endif

// * * * * * * * * * * * * * * * Constructors  * * * * * * * * * * * * * * * //

// Construct a specific field boundary definition by explicitly
// passing all the needed data.
Foam::deviceWALE::deviceWALE
(
    const incompressible::turbulenceModel& foamModel,
    const deviceVolVectorField& devU,
    volScalarField& nutFoam
):
    Foam::deviceTurbulenceModel::deviceTurbulenceModel
    (
        foamModel,
        devU,
        nutFoam
    ),
    delta_(deviceVolScalarField("delta",devU.mesh(),0.0))
{
    dictionary LESDict = foamModel.subOrEmptyDict("LES");
    autoPtr<Foam::LESdelta> delta
    (
        LESdelta::New
        (
            "dummydelta",
            foamModel,
            LESDict
        )
    );
    volScalarField deltaTmp = delta();
    delta_ = deviceVolScalarField(word("delta"), devU.mesh(), deltaTmp);
}

// Default destructor for the class
Foam::deviceWALE::~deviceWALE()
{
}

// * * * * * * * * * * * *  Public Member Functions * * * * * * * * * * * *  //

void Foam::deviceWALE::correct
(
)
{
       Foam::deviceTurbulenceModel::correct();
    correctNut();
}

Foam::tmp<Foam::deviceVolTensorField> Foam::deviceWALE::Sd
(
    const deviceVolTensorField& gradU
) const
{
    tmp<deviceVolTensorField> sdVf(new deviceVolTensorField("sd", gradU.mesh(), tensor()));

    const deviceField<tensor>& igradU = gradU.internalField();
    deviceField<tensor>& isdVf = sdVf.ref().internalField();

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
        const deviceField<tensor>& pgradU = gradU.boundaryField()[patchi];
        deviceField<tensor>& psdVf = sdVf.ref().boundaryField()[patchi];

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
    deviceSynchronize();

    return sdVf;
    // return devSymm(gradU & gradU);
}

Foam::tmp<Foam::deviceVolScalarField> Foam::deviceWALE::k
(
    const deviceVolTensorField& gradU
) const
{
    const scalar Ck = this->Ck_;
    const scalar Cw = this->Cw_;
    const deviceVolScalarField& delta = this->delta();
    const tmp<deviceVolTensorField> sdVf(this->Sd(gradU));
    tmp<deviceVolScalarField> kRet(new deviceVolScalarField("kRet", gradU.mesh(), 0.0));

    tmp<deviceVolScalarField> magSqrSdVf(new deviceVolScalarField("magSqrSd", gradU.mesh(), 0.0));
    tmp<deviceVolScalarField> magSqrSymmGU(new deviceVolScalarField("magSqrSymmGU", gradU.mesh(), 0.0));

    const deviceField<tensor>& igradU = gradU.internalField();
    const deviceField<tensor> isdVf = sdVf().internalField();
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
        const deviceField<tensor>& pgradU = gradU.boundaryField()[patchi];
        const deviceField<tensor> psdVf = sdVf().boundaryField()[patchi];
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
    deviceSynchronize();

    const deviceField<scalar>& idelta = delta.internalField();
    deviceField<scalar>& ikRet = kRet.ref().internalField();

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

        const deviceField<scalar>& pdelta = delta.boundaryField()[patchi];
        const deviceField<scalar>& pmagSqrSdVf = magSqrSdVf.ref().boundaryField()[patchi];
        const deviceField<scalar>& pmagSqrSymmGU = magSqrSymmGU.ref().boundaryField()[patchi];
        deviceField<scalar>& pkRet = kRet.ref().boundaryField()[patchi];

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
    deviceSynchronize();

    return kRet;
}

Foam::tmp<Foam::deviceFvMatrix<Foam::vector>> Foam::deviceWALE::divDevReff
(
    const deviceVolVectorField& U
)
{
    const tmp<deviceVolScalarField> nuEff(this->nuEff());
    const tmp<deviceVolTensorField> gradU(devicefvc::grad(U));
    deviceVolTensorField divArg("(nuEff*dev2(T(grad(U))))", U.mesh(), tensor());

    const deviceField<scalar>& inuEff = nuEff().internalField();
    const deviceField<tensor>& igradU = gradU().internalField();
    deviceField<tensor>& idivArg = divArg.internalField();

    std::visit
    (
        [
            &inuEff,
            &igradU,
            &idivArg
        ]
        (const auto& exec)
        {
            exec.divArgWALE
            (
                inuEff,
                igradU,
                idivArg
            );
        },
        exec_
    );

    label numPatches = gradU().boundaryField().numPatches();
    for (label patchi=0; patchi<numPatches; ++patchi)
    {
        const deviceField<scalar>& pnuEff = nuEff().boundaryField()[patchi];
        const deviceField<tensor>& pgradU = gradU().boundaryField()[patchi];
        deviceField<tensor>& pdivArg = divArg.boundaryField()[patchi];

        std::visit
        (
            [
                &pnuEff,
                &pgradU,
                &pdivArg
            ]
            (const auto& exec)
            {
                exec.divArgWALE
                (
                    pnuEff,
                    pgradU,
                    pdivArg
                );
            },
            exec_
        );

    }
    deviceSynchronize();


    return
    (
      - devicefvc::div(divArg)
      - devicefvm::laplacian(this->nuEff()(), U)
      // - devicefvc::div(this->nuEff()*dev2(T(devicefvc::grad(U))))
      // - devicefvm::laplacian(this->nuEff(), U)
    );
}

void Foam::deviceWALE::correctNut()
{
    const scalar Ck = this->Ck_;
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

    const label numPatches = k().boundaryField().numPatches();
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

    }
    deviceSynchronize();


    // this->nut_ = Ck_*this->delta()*sqrt(this->k(fvc::grad(this->U_)));
    this->nut_.correctBoundaryConditions();

    // Does nothing (check incompressibleTurbulenceModel.H)
    // BasicTurbulenceModel::correctNut();
}

// * * * * * * * * * * * * Private Member Functions  * * * * * * * * * * * * //

// * * * * * * * * * * * * * Non-member functions  * * * * * * * * * * * * * //

// * * * * * * * * * * * *  Explicit instantiations * * * * * * * * * * * *  //

// ************************************************************************* //

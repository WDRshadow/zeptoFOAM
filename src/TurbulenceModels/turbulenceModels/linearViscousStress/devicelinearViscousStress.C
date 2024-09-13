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

#include "devicelinearViscousStress.H"

#include "deviceLESModel.H"
#include "deviceRASModel.H"
#include "devicelaminarModel.H"
#include "deviceIncompressibleTurbulenceModel.H"
#include "deviceTransportModel.H"
#include "devicefvc.H"
#include "devicefvm.H"
#ifdef have_cuda
template <>
Foam::deviceLVSExecutor Foam::devicelinearViscousStress<Foam::deviceLESModel<Foam::deviceIncompressibleTurbulenceModel<Foam::deviceTransportModel>>>::exec_ = cudaLVSExecutor();
template <>
Foam::deviceLVSExecutor Foam::devicelinearViscousStress<Foam::deviceRASModel<Foam::deviceIncompressibleTurbulenceModel<Foam::deviceTransportModel>>>::exec_ = cudaLVSExecutor();
template <>
Foam::deviceLVSExecutor Foam::devicelinearViscousStress<Foam::devicelaminarModel<Foam::deviceIncompressibleTurbulenceModel<Foam::deviceTransportModel>>>::exec_ = cudaLVSExecutor();
#else
template <>
Foam::deviceLVSExecutor Foam::devicelinearViscousStress<Foam::deviceLESModel<Foam::deviceIncompressibleTurbulenceModel<Foam::deviceTransportModel>>>::exec_ = cpuLVSExecutor();
template <>
Foam::deviceLVSExecutor Foam::devicelinearViscousStress<Foam::deviceRASModel<Foam::deviceIncompressibleTurbulenceModel<Foam::deviceTransportModel>>>::exec_ = cpuLVSExecutor();
template <>
Foam::deviceLVSExecutor Foam::devicelinearViscousStress<Foam::devicelaminarModel<Foam::deviceIncompressibleTurbulenceModel<Foam::deviceTransportModel>>>::exec_ = cpuLVSExecutor();
#endif

// * * * * * * * * * * * * * * * * Constructors  * * * * * * * * * * * * * * //

template<class BasicTurbulenceModel>
Foam::devicelinearViscousStress<BasicTurbulenceModel>::devicelinearViscousStress
(
    const word& modelName,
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
        modelName,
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
bool Foam::devicelinearViscousStress<BasicTurbulenceModel>::read()
{
    return BasicTurbulenceModel::read();
}


//template<class BasicTurbulenceModel>
//Foam::tmp<Foam::volSymmTensorField>
//Foam::linearViscousStress<BasicTurbulenceModel>::devRhoReff() const
//{
//    return devRhoReff(this->U_);
//}


//template<class BasicTurbulenceModel>
//Foam::tmp<Foam::volSymmTensorField>
//Foam::linearViscousStress<BasicTurbulenceModel>::devRhoReff
//(
//    const volVectorField& U
//) const
//{
//    return tmp<volSymmTensorField>
//    (
//        new volSymmTensorField
//        (
//            IOobject
//            (
//                IOobject::groupName("devRhoReff", this->alphaRhoPhi_.group()),
//                this->runTime_.timeName(),
//                this->mesh_,
//                IOobject::NO_READ,
//                IOobject::NO_WRITE
//            ),
//            (-(this->alpha_*this->rho_*this->nuEff()))
//           *devTwoSymm(fvc::grad(U))
//        )
//    );
//}


template<class BasicTurbulenceModel>
Foam::tmp<Foam::deviceFvVectorMatrix>
Foam::devicelinearViscousStress<BasicTurbulenceModel>::divDevRhoReff
(
    deviceVolVectorField& U
) const
{
    const tmp<deviceVolScalarField> tnuEff = this->nuEff();
    const deviceVolScalarField& nuEff = tnuEff.cref();
    const tmp<deviceVolTensorField> gradU(devicefvc::grad(U));
    deviceVolTensorField divArg("(nuEff*dev2(T(grad(U))))", U.mesh(), tensor());

    const deviceField<scalar>& inuEff = nuEff.internalField();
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
            exec.divArgLVS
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
        const deviceField<scalar>& pnuEff = nuEff.boundaryField()[patchi];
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
                exec.divArgLVS
                (
                    pnuEff,
                    pgradU,
                    pdivArg
                );
            },
            exec_
        );

    }


    return
    (
      - devicefvc::div(divArg)
      - devicefvm::laplacian(nuEff, U)
    );
    //return
    //(
    //  - fvc::div((this->alpha_*this->rho_*this->nuEff())*dev2(T(fvc::grad(U))))
    //  - fvm::laplacian(this->alpha_*this->rho_*this->nuEff(), U)
    //);
}


template<class BasicTurbulenceModel>
Foam::tmp<Foam::deviceFvVectorMatrix>
Foam::devicelinearViscousStress<BasicTurbulenceModel>::divDevRhoReff
(
    const deviceVolScalarField& rho,
    deviceVolVectorField& U
) const
{
    NotImplemented;
    return this->divDevRhoReff(U);
//    return
//    (
//      - fvc::div((this->alpha_*rho*this->nuEff())*dev2(T(fvc::grad(U))))
//      - fvm::laplacian(this->alpha_*rho*this->nuEff(), U)
//    );
}


template<class BasicTurbulenceModel>
void Foam::devicelinearViscousStress<BasicTurbulenceModel>::correct()
{
    BasicTurbulenceModel::correct();
}


// ************************************************************************* //

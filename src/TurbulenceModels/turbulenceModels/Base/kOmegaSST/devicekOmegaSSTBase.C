/*---------------------------------------------------------------------------*\
-------------------------------------------------------------------------------
    Copyright (C) 2011-2015 OpenFOAM Foundation
    Copyright (C) 2022 Upstream CFD GmbH
    Copyright (C) 2016-2023 OpenCFD Ltd.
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

#include "fvOptions.H"
#include "deviceBound.H"
#include "devicekOmegaSSTBase.H"
#include "deviceVolFieldsFwd.H"
#include "deviceField.H"
#include "deviceGeometricField.H"
#include "deviceGeometricScalarField.H"
#include "deviceeddyViscosity.H"
#include "deviceRASModel.H"
#include "deviceLESeddyViscosity.H"
#include "deviceDESModel.H"
#include "devicekOmegaSSTBaseExecutor.H"
#include "wallDist.H"

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

using deviceEV = Foam::deviceeddyViscosity<Foam::deviceRASModel<Foam::deviceIncompressibleTurbulenceModel<Foam::deviceTransportModel>>>;
using deviceDES = Foam::LESModels::deviceDESModel<Foam::deviceIncompressibleTurbulenceModel<Foam::deviceTransportModel>>;

#define makedevicekOmegaSSTBaseExecutor(deviceModel, exec) \
    template <> Foam::devicekOmegaSSTBaseExecutor          \
    Foam::devicekOmegaSSTBase<deviceModel>::exec_ =        \
    Foam::exec();

#define makedevicekOmegaSSTBaseExecutors(exec)       \
    makedevicekOmegaSSTBaseExecutor(deviceEV, exec)  \
    makedevicekOmegaSSTBaseExecutor(deviceDES, exec)

#ifdef have_cuda
makedevicekOmegaSSTBaseExecutors(cudakOmegaSSTBaseExecutor)
#else
makedevicekOmegaSSTBaseExecutors(cpukOmegaSSTBaseExecutor)
#endif

namespace Foam
{

// * * * * * * * * * * * Protected Member Functions  * * * * * * * * * * * * //

template<class BasicEddyViscosityModel>
tmp<deviceVolScalarField> devicekOmegaSSTBase<BasicEddyViscosityModel>::F1
(
    const deviceVolScalarField& CDkOmega
) const
{
    tmp<deviceVolScalarField> F1Result(new deviceVolScalarField("F1Result", CDkOmega.mesh()));
    //deviceField<scalar>& F1internal = F1Result.ref().internalField();

    std::visit
    (
        [
            this,
            &F1Result,
            &CDkOmega
        ]
        (const auto& exec)
        {
            exec.F1
            (
                this->betaStar_.value(),
                CDkOmega,
                this->k_,
                this->mu(),
                this->omega_,
                this->y_,
                this->rho_,
                this->alphaOmega2_.value(),
                F1Result
            );
        },
        exec_
    );

    //tmp<volScalarField> CDkOmegaPlus = max
    //(
    //    CDkOmega,
    //    dimensionedScalar(dimless/sqr(dimTime), 1.0e-10)
    //);

    //tmp<volScalarField> arg1 = min
    //(
    //    min
    //    (
    //        max
    //        (
    //            (scalar(1)/betaStar_)*sqrt(k_)/(omega_*y_),
    //            scalar(500)*(this->mu()/this->rho_)/(sqr(y_)*omega_)
    //        ),
    //        (4*alphaOmega2_)*k_/(CDkOmegaPlus*sqr(y_))
    //    ),
    //    scalar(10)
    //);

    //return tanh(pow4(arg1));
    return F1Result;
}


template<class BasicEddyViscosityModel>
tmp<deviceVolScalarField> devicekOmegaSSTBase<BasicEddyViscosityModel>::F2() const
{
    //tmp<volScalarField> arg2 = min
    //(
    //    max
    //    (
    //        (scalar(2)/betaStar_)*sqrt(k_)/(omega_*y_),
    //        scalar(500)*(this->mu()/this->rho_)/(sqr(y_)*omega_)
    //    ),
    //    scalar(100)
    //);

    //return tanh(sqr(arg2));
    tmp<deviceVolScalarField> F2Result(new deviceVolScalarField("F2Result", k_.mesh()));

    std::visit
    (
        [
            this,
            &F2Result
        ]
        (const auto& exec)
        {
            exec.F2
            (
                this->betaStar_.value(),
                this->k_,
                this->mu(),
                this->omega_,
                this->y_,
                this->rho_,
                F2Result
            );
        },
        exec_
    );

    return F2Result;
}


template<class BasicEddyViscosityModel>
tmp<deviceVolScalarField> devicekOmegaSSTBase<BasicEddyViscosityModel>::F3() const
{
    //tmp<volScalarField> arg3 = min
    //(
    //    150*(this->mu()/this->rho_)/(omega_*sqr(y_)),
    //    scalar(10)
    //);

    //return 1 - tanh(pow4(arg3));
    tmp<deviceVolScalarField> F3Result(new deviceVolScalarField("F3Result", omega_.mesh()));
    std::visit
    (
        [
            this,
            &F3Result
        ]
        (const auto& exec)
        {
            exec.F3
            (
                this->mu(),
                this->omega_,
                this->y_,
                this->rho_,
                F3Result
            );
        },
        exec_
    );

    return F3Result;
}


template<class BasicEddyViscosityModel>
tmp<deviceVolScalarField> devicekOmegaSSTBase<BasicEddyViscosityModel>::F23() const
{
    tmp<deviceVolScalarField> f23(F2());

    if (F3_)
    {
        f23.ref() *= F3();
    }

    return f23;
}


template<class BasicEddyViscosityModel>
void devicekOmegaSSTBase<BasicEddyViscosityModel>::correctNut
(
    const deviceVolScalarField& S2
)
{
    // Correct the turbulence viscosity
    this->nut_ = a1_.value()*k_/max(a1_.value()*omega_, b1_.value()*F23()*sqrt(S2));
    this->nut_.correctBoundaryConditions();
   // fv::options::New(this->mesh_).correct(this->nut_);
}


template<class BasicEddyViscosityModel>
void devicekOmegaSSTBase<BasicEddyViscosityModel>::correctNut()
{

//    correctNut(2*magSqr(symm(devicefvc::grad(this->U_))));
    correctNut(this->S2(devicefvc::grad(this->U_)));
}


template<class BasicEddyViscosityModel>
Foam::tmp<Foam::deviceVolScalarField> devicekOmegaSSTBase<BasicEddyViscosityModel>::S2
(
    const deviceVolTensorField& gradU
) const
{
    tmp<deviceVolScalarField> S2Result(new deviceVolScalarField("S2Result", gradU.mesh()));

    std::visit
    (
        [
            gradU,
            &S2Result
        ]
        (const auto& exec)
        {
            exec.S2
            (
                gradU,
                S2Result
            );
        },
        exec_
    );
    return S2Result;
    //return 2*magSqr(symm(gradU));
}


template<class BasicEddyViscosityModel>
tmp<deviceScalarField> devicekOmegaSSTBase<BasicEddyViscosityModel>::Pk
(
    const deviceScalarField& G
) const
{
    return min(G, (c1_.value()*betaStar_.value())*this->k_.internalField()*this->omega_.internalField());
}


template<class BasicEddyViscosityModel>
tmp<deviceScalarField> devicekOmegaSSTBase<BasicEddyViscosityModel>::epsilonByk
(
    const deviceVolScalarField& /* F1 not used */,
    const deviceVolTensorField& /* gradU not used */
) const
{
    return betaStar_.value()*omega_.internalField();
}


template<class BasicEddyViscosityModel>
tmp<deviceScalarField> devicekOmegaSSTBase<BasicEddyViscosityModel>::GbyNu0
(
    const deviceVolTensorField& gradU,
    const deviceVolScalarField& /* S2 not used */
) const
{
    //return tmp<deviceScalarField>::New
    //(
    //    gradU() && devTwoSymm(gradU())
    //);
    tmp<deviceScalarField> GbyNu0Result(new deviceScalarField(gradU.internalField().size()));

    std::visit
    (
        [
            gradU,
            &GbyNu0Result
        ]
        (const auto& exec)
        {
            exec.GbyNu0
            (
                gradU,
                GbyNu0Result
            );
        },
        exec_
    );
    return GbyNu0Result;
}


template<class BasicEddyViscosityModel>
tmp<deviceScalarField> devicekOmegaSSTBase<BasicEddyViscosityModel>::GbyNu
(
    const deviceScalarField& GbyNu0,
    const deviceScalarField& F2,
    const deviceScalarField& S2
) const
{
    tmp<deviceScalarField> GbyNuResult(new deviceScalarField(GbyNu0.size()));

    std::visit
    (
        [
            this,
            &GbyNu0,
            &F2,
            &S2,
            &GbyNuResult
        ]
        (const auto& exec)
        {
            exec.GbyNu
            (
                GbyNu0,
                F2,
                S2,
                this->omega(),
                this->a1_.value(),
                this->b1_.value(),
                this->c1_.value(),
                this->betaStar_.value(),
                GbyNuResult
            );
        },
        exec_
    );
    return GbyNuResult;
    //return min
    //(
    //    GbyNu0,
    //    (c1_/a1_)*betaStar_*omega_()*max(a1_*omega_(), b1_*F2*sqrt(S2))
    //);
}


template<class BasicEddyViscosityModel>
tmp<deviceFvScalarMatrix> devicekOmegaSSTBase<BasicEddyViscosityModel>::kSource() const
{
    return tmp<deviceFvScalarMatrix>::New
    (
        k_
    );
}


template<class BasicEddyViscosityModel>
tmp<deviceFvScalarMatrix> devicekOmegaSSTBase<BasicEddyViscosityModel>::omegaSource() const
{
    return tmp<deviceFvScalarMatrix>::New
    (
        omega_
    );
}


template<class BasicEddyViscosityModel>
tmp<deviceFvScalarMatrix> devicekOmegaSSTBase<BasicEddyViscosityModel>::Qsas
(
    const deviceScalarField& S2,
    const deviceScalarField& gamma,
    const deviceScalarField& beta
) const
{
    return tmp<deviceFvScalarMatrix>::New
    (
        omega_
    );
}


// * * * * * * * * * * * * * * * * Constructors  * * * * * * * * * * * * * * //

template<class BasicEddyViscosityModel>
devicekOmegaSSTBase<BasicEddyViscosityModel>::devicekOmegaSSTBase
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
    BasicEddyViscosityModel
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

    alphaK1_
    (
        dimensioned<scalar>::getOrAddToDict
        (
            "alphaK1",
            this->coeffDict_,
            0.85
        )
    ),
    alphaK2_
    (
        dimensioned<scalar>::getOrAddToDict
        (
            "alphaK2",
            this->coeffDict_,
            1.0
        )
    ),
    alphaOmega1_
    (
        dimensioned<scalar>::getOrAddToDict
        (
            "alphaOmega1",
            this->coeffDict_,
            0.5
        )
    ),
    alphaOmega2_
    (
        dimensioned<scalar>::getOrAddToDict
        (
            "alphaOmega2",
            this->coeffDict_,
            0.856
        )
    ),
    gamma1_
    (
        dimensioned<scalar>::getOrAddToDict
        (
            "gamma1",
            this->coeffDict_,
            5.0/9.0
        )
    ),
    gamma2_
    (
        dimensioned<scalar>::getOrAddToDict
        (
            "gamma2",
            this->coeffDict_,
            0.44
        )
    ),
    beta1_
    (
        dimensioned<scalar>::getOrAddToDict
        (
            "beta1",
            this->coeffDict_,
            0.075
        )
    ),
    beta2_
    (
        dimensioned<scalar>::getOrAddToDict
        (
            "beta2",
            this->coeffDict_,
            0.0828
        )
    ),
    betaStar_
    (
        dimensioned<scalar>::getOrAddToDict
        (
            "betaStar",
            this->coeffDict_,
            0.09
        )
    ),
    a1_
    (
        dimensioned<scalar>::getOrAddToDict
        (
            "a1",
            this->coeffDict_,
            0.31
        )
    ),
    b1_
    (
        dimensioned<scalar>::getOrAddToDict
        (
            "b1",
            this->coeffDict_,
            1.0
        )
    ),
    c1_
    (
        dimensioned<scalar>::getOrAddToDict
        (
            "c1",
            this->coeffDict_,
            10.0
        )
    ),
    F3_
    (
        Switch::getOrAddToDict
        (
            "F3",
            this->coeffDict_,
            false
        )
    ),
    yFoam_(wallDist::New(this->mesh_.openFoamMesh()).y()),
    //omega_("omega",this->mesh_),
    //k_("k",this->mesh_),
    kFoam_
    (
        IOobject
        (
            IOobject::groupName("k", alphaRhoPhi.geometricField().group()),
            this->runTime_.timeName(),
            this->mesh_.openFoamMesh(),
            IOobject::MUST_READ,
            IOobject::AUTO_WRITE
        ),
        this->mesh_.openFoamMesh()
    ),
    omegaFoam_
    (
        IOobject
        (
            IOobject::groupName("omega", alphaRhoPhi.geometricField().group()),
            this->runTime_.timeName(),
            this->mesh_.openFoamMesh(),
            IOobject::MUST_READ,
            IOobject::AUTO_WRITE
        ),
        this->mesh_.openFoamMesh()
    ),
    y_("y",this->mesh_),
    k_
    (
        "k",
        this->mesh_,
        this->kFoam_
    ),
    omega_
    (
        "omega",
        this->mesh_,
        this->omegaFoam_
    ),
    G_(this->mesh_.nCells()),
    decayControl_
    (
        Switch::getOrAddToDict
        (
            "decayControl",
            this->coeffDict_,
            false
        )
    ),
    kInf_
    (
        dimensioned<scalar>::getOrAddToDict
        (
            "kInf",
            this->coeffDict_,
            kFoam_.dimensions(),
            0
        )
    ),
    omegaInf_
    (
        dimensioned<scalar>::getOrAddToDict
        (
            "omegaInf",
            this->coeffDict_,
            omegaFoam_.dimensions(),
            0
        )
    )
{
    y_.copyIn(yFoam_);
    //k_ = deviceVolScalarField("k",this->mesh_, kFoam_);
    //omega_ = deviceVolScalarField("omega",this->mesh_, omegaFoam_);
    bound(k_, this->kMin_);
    bound(omega_, this->omegaMin_);

    setDecayControl(this->coeffDict_);
}


// * * * * * * * * * * * * * * * Member Functions  * * * * * * * * * * * * * //

template<class BasicEddyViscosityModel>
void devicekOmegaSSTBase<BasicEddyViscosityModel>::setDecayControl
(
    const dictionary& dict
)
{
    decayControl_.readIfPresent("decayControl", dict);

    if (decayControl_)
    {
        kInf_.read(dict);
        omegaInf_.read(dict);

        Info<< "    Employing decay control with kInf:" << kInf_
            << " and omegaInf:" << omegaInf_ << endl;
    }
    else
    {
        kInf_.value() = 0;
        omegaInf_.value() = 0;
    }
}


template<class BasicEddyViscosityModel>
bool devicekOmegaSSTBase<BasicEddyViscosityModel>::read()
{
    if (BasicEddyViscosityModel::read())
    {
        alphaK1_.readIfPresent(this->coeffDict());
        alphaK2_.readIfPresent(this->coeffDict());
        alphaOmega1_.readIfPresent(this->coeffDict());
        alphaOmega2_.readIfPresent(this->coeffDict());
        gamma1_.readIfPresent(this->coeffDict());
        gamma2_.readIfPresent(this->coeffDict());
        beta1_.readIfPresent(this->coeffDict());
        beta2_.readIfPresent(this->coeffDict());
        betaStar_.readIfPresent(this->coeffDict());
        a1_.readIfPresent(this->coeffDict());
        b1_.readIfPresent(this->coeffDict());
        c1_.readIfPresent(this->coeffDict());
        F3_.readIfPresent("F3", this->coeffDict());

        setDecayControl(this->coeffDict());

        return true;
    }

    return false;
}


template<class BasicEddyViscosityModel>
void devicekOmegaSSTBase<BasicEddyViscosityModel>::correct()
{
    if (!this->turbulence_)
    {
        return;
    }

    // Local references
    const alphaField& alpha = this->alpha_;
    const rhoField& rho = this->rho_;
    const deviceSurfaceScalarField& alphaRhoPhi = this->alphaRhoPhi_;
    const deviceVolVectorField& U = this->U_;
    deviceVolScalarField& nut = this->nut_;
    fv::options& fvOptions(fv::options::New(this->mesh_.openFoamMesh()));

    BasicEddyViscosityModel::correct();

    const deviceVolScalarField divUVol
    (
        devicefvc::div(devicefvc::absolute(this->phi(), U))
    );

    const deviceScalarField& divU = divUVol.internalField();

    tmp<deviceVolTensorField> tgradU = devicefvc::grad(U);
    const deviceVolScalarField S2(this->S2(tgradU()));
    deviceScalarField GbyNu0(this->GbyNu0(tgradU(), S2));
    G_ = deviceScalarField(nut.internalField()*GbyNu0);

    // - boundary condition changes a cell value
    // - normally this would be triggered through correctBoundaryConditions
    // - which would do
    //      - fvPatchField::evaluate() which calls
    //      - fvPatchField::updateCoeffs()
    // - however any processor boundary conditions already start sending
    //   at initEvaluate so would send over the old value.
    // - avoid this by explicitly calling updateCoeffs early and then
    //   only doing the boundary conditions that rely on initEvaluate
    //   (currently only coupled ones)

    //- 1. Explicitly swap values on coupled boundary conditions
    // Update omega and G at the wall
    omega_.boundaryField().updateCoeffs();
    // omegaWallFunctions change the cell value! Make sure to push these to
    // coupled neighbours. Note that we want to avoid the re-updateCoeffs
    // of the wallFunctions so make sure to bypass the evaluate on
    // those patches and only do the coupled ones.
    omega_.boundaryField().evaluateCoupled();

    ////- 2. Make sure the boundary condition calls updateCoeffs from
    ////     initEvaluate
    ////     (so before any swap is done - requires all coupled bcs to be
    ////      after wall bcs. Unfortunately this conflicts with cyclicACMI)
    //omega_.correctBoundaryConditions();

    const deviceVolScalarField CDkOmega
    (
        (2*alphaOmega2_.value())*(devicefvc::grad(k_) & devicefvc::grad(omega_))/omega_
    );

    const deviceVolScalarField F1(this->F1(CDkOmega));
    const deviceVolScalarField F23(this->F23());

    {
        const deviceScalarField gamma(this->gamma(F1.internalField()));
        const deviceScalarField beta(this->beta(F1.internalField()));

        GbyNu0 = GbyNu(GbyNu0, F23.internalField(), S2.internalField());

        if (typeid(rho) == typeid(geometricOneField) && typeid(alpha) == typeid(geometricOneField))
        {
            // Turbulent frequency equation
            tmp<deviceFvScalarMatrix> omegaEqn
            (
                devicefvm::ddt(omega_)
              + devicefvm::div(alphaRhoPhi, omega_)
              - devicefvm::laplacian(DomegaEff(F1), omega_)
             ==
                gamma*GbyNu0
              - devicefvm::SuSp((2.0/3.0)*gamma*divU, omega_)
              - devicefvm::Sp(beta*omega_.internalField(), omega_)
              - devicefvm::SuSp
                (
                    (F1.internalField() - scalar(1))*CDkOmega.internalField()/omega_.internalField(),
                    omega_
                )
              + beta*sqr(omegaInf_.value())
              + Qsas(S2.internalField(), gamma, beta)
              + omegaSource()
              //+ fvOptions(alpha, rho, omega_)
            );

            omegaEqn.ref().relax();
            //fvOptions.constrain(omegaEqn.ref());
            omegaEqn.ref().boundaryManipulate(omega_.boundaryField());
            solve(omegaEqn);
            //fvOptions.correct(omega_);
            bound(omega_, this->omegaMin_);
        }
        else
        {
            Info << "Compressible case" << endl;
            NotImplemented;
        }
    }

    {
        if (typeid(rho) == typeid(geometricOneField) && typeid(alpha) == typeid(geometricOneField))
        {
            // Turbulent kinetic energy equation
            tmp<deviceFvScalarMatrix> kEqn
            (
                devicefvm::ddt(k_)
              + devicefvm::div(alphaRhoPhi, k_)
              - devicefvm::laplacian(DkEff(F1), k_)
             ==
                Pk(G_)
              - devicefvm::SuSp((2.0/3.0)*divU, k_)
              - devicefvm::Sp(epsilonByk(F1, tgradU()), k_)
              + betaStar_.value()*omegaInf_.value()*kInf_.value()
              + kSource()
              //+ fvOptions(alpha, rho, k_)
            );

            tgradU.clear();

            kEqn.ref().relax();
           // fvOptions.constrain(kEqn.ref());
            solve(kEqn);
           // fvOptions.correct(k_);
           bound(k_, this->kMin_);
        }
        else
        {
            Info << "Compressible case" << endl;
            NotImplemented;
        }
    }
//
    correctNut(S2);
}


// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

} // End namespace Foam

// ************************************************************************* //

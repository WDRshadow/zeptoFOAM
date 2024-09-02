/*---------------------------------------------------------------------------*\
  =========                 |
  \\      /  F ield         | OpenFOAM: The Open Source CFD Toolbox
   \\    /   O peration     |
    \\  /    A nd           | www.openfoam.com
     \\/     M anipulation  |
-------------------------------------------------------------------------------
    Copyright (C) 2011-2015 OpenFOAM Foundation
    Copyright (C) 2022 Upstream CFD GmbH
    Copyright (C) 2016-2023 OpenCFD Ltd.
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

#include "fvOptions.H"
#include "bound.H"
#include "devicekOmegaSSTBase.H"
#include "deviceVolFieldsFwd.H"
#include "deviceField.H"
#include "deviceGeometricField.H"
#include "deviceeddyViscosity.H"
#include "deviceRASModel.H"
#include "devicekOmegaSSTBaseExecutor.H"
#include "wallDist.H"

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

using deviceEV = Foam::deviceeddyViscosity<Foam::deviceRASModel<Foam::deviceIncompressibleTurbulenceModel<Foam::deviceTransportModel>>>;

#ifdef have_cuda
template <>
Foam::devicekOmegaSSTBaseExecutor Foam::devicekOmegaSSTBase<deviceEV>::exec_ = Foam::cudakOmegaSSTBaseExecutor();
#else
template <>
Foam::devicekOmegaSSTBaseExecutor Foam::devicekOmegaSSTBase<deviceEV>::exec_ = Foam::cpukOmegaSSTBaseExecutor();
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
//
//
//template<class BasicEddyViscosityModel>
//void kOmegaSSTBase<BasicEddyViscosityModel>::correctNut
//(
//    const volScalarField& S2
//)
//{
//    // Correct the turbulence viscosity
//    this->nut_ = a1_*k_/max(a1_*omega_, b1_*F23()*sqrt(S2));
//    this->nut_.correctBoundaryConditions();
//    fv::options::New(this->mesh_).correct(this->nut_);
//}
//
//
//template<class BasicEddyViscosityModel>
//void kOmegaSSTBase<BasicEddyViscosityModel>::correctNut()
//{
//    correctNut(2*magSqr(symm(fvc::grad(this->U_))));
//}
//
//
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
//
//
//template<class BasicEddyViscosityModel>
//tmp<volScalarField::Internal> kOmegaSSTBase<BasicEddyViscosityModel>::Pk
//(
//    const volScalarField::Internal& G
//) const
//{
//    return min(G, (c1_*betaStar_)*this->k_()*this->omega_());
//}
//
//
//template<class BasicEddyViscosityModel>
//tmp<volScalarField::Internal> kOmegaSSTBase<BasicEddyViscosityModel>::epsilonByk
//(
//    const volScalarField& /* F1 not used */,
//    const volTensorField& /* gradU not used */
//) const
//{
//    return betaStar_*omega_();
//}
//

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
//
//
//template<class BasicEddyViscosityModel>
//tmp<fvScalarMatrix> kOmegaSSTBase<BasicEddyViscosityModel>::kSource() const
//{
//    return tmp<fvScalarMatrix>::New
//    (
//        k_,
//        dimVolume*this->rho_.dimensions()*k_.dimensions()/dimTime
//    );
//}
//
//
//template<class BasicEddyViscosityModel>
//tmp<fvScalarMatrix> kOmegaSSTBase<BasicEddyViscosityModel>::omegaSource() const
//{
//    return tmp<fvScalarMatrix>::New
//    (
//        omega_,
//        dimVolume*this->rho_.dimensions()*omega_.dimensions()/dimTime
//    );
//}
//
//
//template<class BasicEddyViscosityModel>
//tmp<fvScalarMatrix> kOmegaSSTBase<BasicEddyViscosityModel>::Qsas
//(
//    const volScalarField::Internal& S2,
//    const volScalarField::Internal& gamma,
//    const volScalarField::Internal& beta
//) const
//{
//    return tmp<fvScalarMatrix>::New
//    (
//        omega_,
//        dimVolume*this->rho_.dimensions()*omega_.dimensions()/dimTime
//    );
//}
//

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
    y_("y",this->mesh_),
    omega_("omega",this->mesh_),
    k_("k",this->mesh_),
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
    //k_
    //(
    //	"k",
    //    this->mesh_,
	//	kFoam_
    //),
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
    //omega_
    //(
    //	"omega",
    //    this->mesh_,
	//	omegaFoam_
    //),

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
	k_ = deviceVolScalarField("k",this->mesh_, kFoam_);
	omega_ = deviceVolScalarField("omega",this->mesh_, omegaFoam_);
    //bound(k_, this->kMin_);
    //bound(omega_, this->omegaMin_);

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
    deviceScalarField G(nut.internalField()*GbyNu0);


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
    //omega_.boundaryFieldRef().template evaluateCoupled<coupledFvPatch>();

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

        // Turbulent frequency equation
//        tmp<fvScalarMatrix> omegaEqn
//        (
//            fvm::ddt(alpha, rho, omega_)
//          + fvm::div(alphaRhoPhi, omega_)
//          - fvm::laplacian(alpha*rho*DomegaEff(F1), omega_)
//         ==
//            alpha()*rho()*gamma*GbyNu0
//          - fvm::SuSp((2.0/3.0)*alpha()*rho()*gamma*divU, omega_)
//          - fvm::Sp(alpha()*rho()*beta*omega_(), omega_)
//          - fvm::SuSp
//            (
//                alpha()*rho()*(F1() - scalar(1))*CDkOmega()/omega_(),
//                omega_
//            )
//          + alpha()*rho()*beta*sqr(omegaInf_)
//          + Qsas(S2(), gamma, beta)
//          + omegaSource()
//          + fvOptions(alpha, rho, omega_)
//        );
//
//        omegaEqn.ref().relax();
//        fvOptions.constrain(omegaEqn.ref());
//        omegaEqn.ref().boundaryManipulate(omega_.boundaryFieldRef());
//        solve(omegaEqn);
//        fvOptions.correct(omega_);
//        bound(omega_, this->omegaMin_);
//    }
//
//    {
//        // Turbulent kinetic energy equation
//        tmp<fvScalarMatrix> kEqn
//        (
//            fvm::ddt(alpha, rho, k_)
//          + fvm::div(alphaRhoPhi, k_)
//          - fvm::laplacian(alpha*rho*DkEff(F1), k_)
//         ==
//            alpha()*rho()*Pk(G)
//          - fvm::SuSp((2.0/3.0)*alpha()*rho()*divU, k_)
//          - fvm::Sp(alpha()*rho()*epsilonByk(F1, tgradU()), k_)
//          + alpha()*rho()*betaStar_*omegaInf_*kInf_
//          + kSource()
//          + fvOptions(alpha, rho, k_)
//        );
//
//        tgradU.clear();
//
//        kEqn.ref().relax();
//        fvOptions.constrain(kEqn.ref());
//        solve(kEqn);
//        fvOptions.correct(k_);
//        bound(k_, this->kMin_);
    }
//
//    correctNut(S2);
}


// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

} // End namespace Foam

// ************************************************************************* //

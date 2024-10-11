/*---------------------------------------------------------------------------*\
-------------------------------------------------------------------------------
    Copyright (C) 2015 OpenFOAM Foundation
    Copyright (C) 2022 Upstream CFD GmbH
    Copyright (C) 2016-2022 OpenCFD Ltd.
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

#include "devicekOmegaSSTDES.H"

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

using deviceTurbModel = Foam::deviceIncompressibleTurbulenceModel<Foam::deviceTransportModel>;

#define makekOmegaSSTDESExecutor(deviceModel, exec)          \
    template <> Foam::devicekOmegaSSTDESExecutor             \
    Foam::LESModels::devicekOmegaSSTDES<deviceModel>::exec_ = \
    Foam::exec();

#define makekOmegaSSTDESExecutors(exec)             \
    makekOmegaSSTDESExecutor(deviceTurbModel, exec)

#ifdef have_cuda
makekOmegaSSTDESExecutors(cudakOmegaSSTDESExecutor)
#else
makekOmegaSSTDESExecutors(cpukOmegaSSTDESExecutor)
#endif

namespace Foam
{
namespace LESModels
{

// * * * * * * * * * * * * Protected Member Functions  * * * * * * * * * * * //

template<class BasicTurbulenceModel>
void devicekOmegaSSTDES<BasicTurbulenceModel>::correctNut(const deviceVolScalarField& S2)
{
    // Correct the turbulence viscosity
    devicekOmegaSSTBase<deviceDESModel<BasicTurbulenceModel>>::correctNut(S2);

    // Correct the turbulence thermal diffusivity
    BasicTurbulenceModel::correctNut();
}


template<class BasicTurbulenceModel>
void devicekOmegaSSTDES<BasicTurbulenceModel>::correctNut()
{
    /* correctNut(2*magSqr(symm(devicefvc::grad(this->U_)))); */
}


template<class BasicTurbulenceModel>
tmp<deviceVolScalarField> devicekOmegaSSTDES<BasicTurbulenceModel>::r
(
    const deviceVolScalarField& nur,
    const deviceVolScalarField& magGradU
) const
{
    const scalar eps = SMALL;

    /* tmp<deviceVolScalarField> tr =
        min(nur/(max(magGradU, eps)*sqr(this->kappa_*this->y_)), scalar(10));

    tr.ref().boundaryFieldRef() == 0;

    return tr; */
    return tmp<deviceVolScalarField>::New("TMP", magGradU.mesh(), Zero); // WIP: Remove when finished
}


template<class BasicTurbulenceModel>
tmp<deviceVolScalarField> devicekOmegaSSTDES<BasicTurbulenceModel>::S2
(
    const deviceVolTensorField& gradU
) const
{
    tmp<deviceVolScalarField> tS2 =
        devicekOmegaSSTBase<deviceDESModel<BasicTurbulenceModel>>::S2(gradU);

    /* if (this->useSigma_)
    {
        deviceVolScalarField& S2 = tS2.ref();

        const deviceVolScalarField& k = this->k_;
        const deviceVolScalarField& omega = this->omega_;

        const deviceVolScalarField CDkOmega
        (
            (2*this->alphaOmega2_)*(fvc::grad(k) & fvc::grad(omega))/omega
        );

        const deviceVolScalarField F1(this->F1(CDkOmega));

        const deviceVolScalarField CDES(this->CDES(F1));
        const deviceVolScalarField dTilda(this->dTilda(mag(gradU), CDES));
        const deviceVolScalarField lengthScaleRAS(this->lengthScaleRAS());
        const deviceVolScalarField Ssigma(this->Ssigma(gradU));

        S2 =
            pos(dTilda - lengthScaleRAS)*S2
          + (scalar(1) - pos(dTilda - lengthScaleRAS))*sqr(Ssigma);
    } */

    return tS2;
}


template<class BasicTurbulenceModel>
tmp<deviceVolScalarField> devicekOmegaSSTDES<BasicTurbulenceModel>::dTilda
(
    const deviceVolScalarField& magGradU,
    const deviceVolScalarField& CDES
) const
{
    /* return min(lengthScaleLES(CDES), lengthScaleRAS()); */
    return tmp<deviceVolScalarField>::New("TMP", magGradU.mesh(), Zero); // WIP: Remove when finished
}


template<class BasicTurbulenceModel>
tmp<deviceField<scalar>> devicekOmegaSSTDES<BasicTurbulenceModel>::epsilonByk
(
    const deviceVolScalarField& F1,
    const deviceVolTensorField& gradU
) const
{
    /* deviceVolScalarField CDES(this->CDES(F1));
    return sqrt(this->k_())/dTilda(mag(gradU), CDES)()(); */
    return tmp<deviceField<scalar>>::New(gradU.internalField().size(), Zero); // WIP: Remove when finished
}


template<class BasicTurbulenceModel>
tmp<deviceField<scalar>> devicekOmegaSSTDES<BasicTurbulenceModel>::GbyNu0
(
    const deviceVolTensorField& gradU,
    const deviceVolScalarField& S2
) const
{
    if (this->useSigma_)
    {
        return tmp<deviceField<scalar>>::New(S2.internalField());
    }

    return
        devicekOmegaSSTBase<deviceDESModel<BasicTurbulenceModel>>::GbyNu0(gradU, S2);
}


template<class BasicTurbulenceModel>
tmp<deviceField<scalar>> devicekOmegaSSTDES<BasicTurbulenceModel>::GbyNu
(
    const deviceField<scalar>& GbyNu0,
    const deviceField<scalar>& F2,
    const deviceField<scalar>& S2
) const
{
    return GbyNu0; // Unlimited
}


// * * * * * * * * * * * * * * * * Constructors  * * * * * * * * * * * * * * //

template<class BasicTurbulenceModel>
devicekOmegaSSTDES<BasicTurbulenceModel>::devicekOmegaSSTDES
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
    devicekOmegaSSTBase<deviceDESModel<BasicTurbulenceModel>>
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
    useSigma_
    (
        Switch::getOrAddToDict
        (
            "useSigma",
            this->coeffDict_,
            false
        )
    ),
    kappa_
    (
        dimensioned<scalar>::getOrAddToDict
        (
            "kappa",
            this->coeffDict_,
            0.41
        )
    ),
    CDESkom_
    (
        dimensioned<scalar>::getOrAddToDict
        (
            "CDESkom",
            this->coeffDict_,
            0.82
        )
    ),
    CDESkeps_
    (
        dimensioned<scalar>::getOrAddToDict
        (
            "CDESkeps",
            this->coeffDict_,
            0.60
        )
    )
{
    // Note: Ctrans coeff is model specific; for k-w = 60
    this->Ctrans_ =
        dimensioned<scalar>::getOrAddToDict("Ctrans", this->coeffDict_, 60.0);

    if (type == typeName)
    {
        WarningInFunction
            << "This model is not recommended and will be deprecated in future "
            << "releases. Please consider using the DDES/IDDES versions instead"
            << endl;

        this->printCoeffs(type);
    }
}


// * * * * * * * * * * * * * * * Member Functions  * * * * * * * * * * * * * //

template<class BasicTurbulenceModel>
bool devicekOmegaSSTDES<BasicTurbulenceModel>::read()
{
    if (devicekOmegaSSTBase<deviceDESModel<BasicTurbulenceModel>>::read())
    {
        useSigma_.readIfPresent("useSigma", this->coeffDict());
        kappa_.readIfPresent(this->coeffDict());
        CDESkom_.readIfPresent(this->coeffDict());
        CDESkeps_.readIfPresent(this->coeffDict());

        return true;
    }

    return false;
}


template<class BasicTurbulenceModel>
Foam::tmp<Foam::deviceVolScalarField>
devicekOmegaSSTDES<BasicTurbulenceModel>::lengthScaleRAS() const
{
    const deviceVolScalarField& k = this->k_;
    const deviceVolScalarField& omega = this->omega_;

    /* return sqrt(k)/(this->betaStar_*omega); */
    return tmp<deviceVolScalarField>::New("TMP", k.mesh(), Zero); // WIP: Remove when finished
}


template<class BasicTurbulenceModel>
Foam::tmp<Foam::deviceVolScalarField>
devicekOmegaSSTDES<BasicTurbulenceModel>::lengthScaleLES
(
    const deviceVolScalarField& CDES
) const
{
    return CDES*this->delta();
}


template<class BasicTurbulenceModel>
tmp<deviceVolScalarField> devicekOmegaSSTDES<BasicTurbulenceModel>::LESRegion() const
{
    const deviceVolScalarField& k = this->k_;
    const deviceVolScalarField& omega = this->omega_;
    const deviceVolVectorField& U = this->U_;

    /* const deviceVolScalarField CDkOmega
    (
        (2*this->alphaOmega2_)*(fvc::grad(k) & fvc::grad(omega))/omega
    );

    const deviceVolScalarField F1(this->F1(CDkOmega));

    return tmp<deviceVolScalarField>::New
    (
        IOobject::scopedName("DES", "LESRegion"),
        neg(dTilda(mag(fvc::grad(U)), CDES(F1)) - lengthScaleRAS())
    ); */
    return tmp<deviceVolScalarField>::New("TMP", k.mesh(), Zero); // WIP: Remove when finished
}


// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

} // End namespace LESModels
} // End namespace Foam

// ************************************************************************* //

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
    const tmp<deviceVolTensorField> tgradU = devicefvc::grad(this->U_);
    const deviceVolTensorField& gradU = tgradU.cref();
    tmp<deviceVolScalarField> tS2 = tmp<deviceVolScalarField>::New("S2", gradU.mesh(), Zero);
    deviceVolScalarField& S2 = tS2.ref();

    // Internal field
    const deviceField<tensor>& igradU = gradU.internalField();
    deviceField<scalar>& iS2 = S2.internalField();

    std::visit
    (
        [
            &igradU,
            &iS2
        ]
        (const auto& exec)
        {
            exec.correctNutExecutor
            (
                igradU,
                iS2
            );
        },
        exec_
    );

    // Boundary patches
    const label nPatches = gradU.boundaryField().numPatches();
    for (label patchi = 0; patchi < nPatches; ++patchi)
    {
        const deviceField<tensor>& pgradU = gradU.boundaryField()[patchi];
        deviceField<scalar>& pS2 = S2.boundaryField()[patchi];

        std::visit
        (
            [
                &pgradU,
                &pS2
            ]
            (const auto& exec)
            {
                exec.correctNutExecutor
                (
                    pgradU,
                    pS2
                );
            },
            exec_
        );
    }

    correctNut(S2);
}


template<class BasicTurbulenceModel>
tmp<deviceVolScalarField> devicekOmegaSSTDES<BasicTurbulenceModel>::r
(
    const deviceVolScalarField& nur,
    const deviceVolScalarField& magGradU
) const
{
    tmp<deviceVolScalarField> tr = tmp<deviceVolScalarField>::New("tr", magGradU.mesh(), Zero);

    const scalar& kappa = this->kappa_.value();
    const deviceVolScalarField& y = this->y_;

    // Internal field
    const deviceField<scalar>& inur = nur.internalField();
    const deviceField<scalar>& imagGradU = magGradU.internalField();
    const deviceField<scalar>& iy = y.internalField();
    deviceField<scalar>& itr = tr.ref().internalField();

    std::visit
    (
        [
            kappa,
            &inur,
            &imagGradU,
            &iy,
            &itr
        ]
        (const auto& exec)
        {
            exec.rExecutor
            (
                kappa,
                inur,
                imagGradU,
                iy,
                itr
            );
        },
        exec_
    );

    // Boundary patches
    const label nPatches = magGradU.boundaryField().numPatches();
    for (label patchi = 0; patchi < nPatches; ++patchi)
    {
        const deviceField<scalar>& pnur = nur.boundaryField()[patchi];
        const deviceField<scalar>& pmagGradU = magGradU.boundaryField()[patchi];
        const deviceField<scalar>& py = y.boundaryField()[patchi];
        deviceField<scalar>& ptr = tr.ref().boundaryField()[patchi];

        std::visit
        (
            [
                kappa,
                &pnur,
                &pmagGradU,
                &py,
                &ptr
            ]
            (const auto& exec)
            {
                exec.rExecutor
                (
                    kappa,
                    pnur,
                    pmagGradU,
                    py,
                    ptr
                );
            },
            exec_
        );
    }

    // tr.ref().boundaryFieldRef() == 0;

    return tr;
}


template<class BasicTurbulenceModel>
tmp<deviceVolScalarField> devicekOmegaSSTDES<BasicTurbulenceModel>::S2
(
    const deviceVolTensorField& gradU
) const
{
    tmp<deviceVolScalarField> tS2 =
        devicekOmegaSSTBase<deviceDESModel<BasicTurbulenceModel>>::S2(gradU);

    if (this->useSigma_)
    {
        deviceVolScalarField& S2 = tS2.ref();

        const deviceVolScalarField& k = this->k_;
        const deviceVolScalarField& omega = this->omega_;

        const scalar& alphaOmega2 = this->alphaOmega2_.value();

        const tmp<deviceVolVectorField> tgradk = devicefvc::grad(k);
        const deviceVolVectorField gradk = tgradk.cref();
        const tmp<deviceVolVectorField> tgradOmega = devicefvc::grad(omega);
        const deviceVolVectorField gradOmega = tgradOmega.cref();

        tmp<deviceVolScalarField> tCDkOmega = tmp<deviceVolScalarField>::New("CDkOmega", gradU.mesh(), Zero);
        deviceVolScalarField& CDkOmega = tCDkOmega.ref();

        // Internal field
        const deviceField<vector>& igradk = gradk.internalField();
        const deviceField<vector>& igradOmega = gradOmega.internalField();
        const deviceField<scalar>& iomega = omega.internalField();
        deviceField<scalar>& iCDkOmega = CDkOmega.internalField();

        std::visit
        (
            [
                alphaOmega2,
                &igradk,
                &igradOmega,
                &iomega,
                &iCDkOmega
            ]
            (const auto& exec)
            {
                exec.computeCDkOmegaExecutor
                (
                    alphaOmega2,
                    igradk,
                    igradOmega,
                    iomega,
                    iCDkOmega
                );
            },
            exec_
        );

        // Boundary patches
        for (label patchi = 0; patchi < CDkOmega.boundaryField().numPatches(); ++patchi)
        {
            const deviceField<vector>& pgradk = gradk.boundaryField()[patchi];
            const deviceField<vector>& pgradOmega = gradOmega.boundaryField()[patchi];
            const deviceField<scalar>& pomega = omega.boundaryField()[patchi];
            deviceField<scalar>& pCDkOmega = CDkOmega.boundaryField()[patchi];

            std::visit
            (
                [
                    alphaOmega2,
                    &pgradk,
                    &pgradOmega,
                    &pomega,
                    &pCDkOmega
                ]
                (const auto& exec)
                {
                    exec.computeCDkOmegaExecutor
                    (
                        alphaOmega2,
                        pgradk,
                        pgradOmega,
                        pomega,
                        pCDkOmega
                    );
                },
                exec_
            );
        }

        const deviceVolScalarField F1(this->F1(CDkOmega));

        const deviceVolScalarField CDES(this->CDES(F1));
        const deviceVolScalarField dTilda(this->dTilda(mag(gradU), CDES));
        const deviceVolScalarField lengthScaleRAS(this->lengthScaleRAS());
        const deviceVolScalarField Ssigma(this->Ssigma(gradU));

        // Internal field
        const deviceField<scalar>& idTilda = dTilda.internalField();
        const deviceField<scalar>& ilengthScaleRAS = lengthScaleRAS.internalField();
        const deviceField<scalar>& iSsigma = Ssigma.internalField();
        deviceField<scalar>& iS2 = S2.internalField();

        std::visit
        (
            [
                &idTilda,
                &ilengthScaleRAS,
                &iSsigma,
                &iS2
            ]
            (const auto& exec)
            {
                exec.computeS2Executor
                (
                    idTilda,
                    ilengthScaleRAS,
                    iSsigma,
                    iS2
                );
            },
            exec_
        );

        // Boundary patches
        for (label patchi = 0; patchi < S2.boundaryField().numPatches(); ++patchi)
        {
            const deviceField<scalar>& pdTilda = dTilda.boundaryField()[patchi];
            const deviceField<scalar>& plengthScaleRAS = lengthScaleRAS.boundaryField()[patchi];
            const deviceField<scalar>& pSsigma = Ssigma.boundaryField()[patchi];
            deviceField<scalar>& pS2 = S2.boundaryField()[patchi];

            std::visit
            (
                [
                    &pdTilda,
                    &plengthScaleRAS,
                    &pSsigma,
                    &pS2
                ]
                (const auto& exec)
                {
                    exec.computeS2Executor
                    (
                        pdTilda,
                        plengthScaleRAS,
                        pSsigma,
                        pS2
                    );
                },
                exec_
            );        /* S2 = pos(dTilda - lengthScaleRAS)*S2
          + (scalar(1) - pos(dTilda - lengthScaleRAS))*sqr(Ssigma); // where pos(s) = (s > 0) ? 1 : 0*/
        }

    }

    return tS2;
}


template<class BasicTurbulenceModel>
tmp<deviceVolScalarField> devicekOmegaSSTDES<BasicTurbulenceModel>::dTilda
(
    const deviceVolScalarField& magGradU,
    const deviceVolScalarField& CDES
) const
{
    return min(lengthScaleLES(CDES), lengthScaleRAS());
}


template<class BasicTurbulenceModel>
tmp<deviceField<scalar>> devicekOmegaSSTDES<BasicTurbulenceModel>::epsilonByk
(
    const deviceVolScalarField& F1,
    const deviceVolTensorField& gradU
) const
{
    deviceVolScalarField CDES(this->CDES(F1));
    return sqrt(this->k_.internalField())()/dTilda(mag(gradU), CDES)().internalField();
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
    const scalar& betaStar = this->betaStar_.value();
    return sqrt(k)/(omega*betaStar);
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

    const scalar& alphaOmega2 = this->alphaOmega2_.value();

    const tmp<deviceVolVectorField> tgradk = devicefvc::grad(k);
    const deviceVolVectorField gradk = tgradk.cref();
    const tmp<deviceVolVectorField> tgradOmega = devicefvc::grad(omega);
    const deviceVolVectorField gradOmega = tgradOmega.cref();

    tmp<deviceVolScalarField> tCDkOmega = tmp<deviceVolScalarField>::New("CDkOmega", U.mesh(), Zero);
    deviceVolScalarField& CDkOmega = tCDkOmega.ref();

    // Internal field
    const deviceField<vector>& igradk = gradk.internalField();
    const deviceField<vector>& igradOmega = gradOmega.internalField();
    const deviceField<scalar>& iomega = omega.internalField();
    deviceField<scalar>& iCDkOmega = CDkOmega.internalField();

    std::visit
    (
        [
            alphaOmega2,
            &igradk,
            &igradOmega,
            &iomega,
            &iCDkOmega
        ]
        (const auto& exec)
        {
            exec.computeCDkOmegaExecutor
            (
                alphaOmega2,
                igradk,
                igradOmega,
                iomega,
                iCDkOmega
            );
        },
        exec_
    );

    // Boundary patches
    for (label patchi = 0; patchi < CDkOmega.boundaryField().numPatches(); ++patchi)
    {
        const deviceField<vector>& pgradk = gradk.boundaryField()[patchi];
        const deviceField<vector>& pgradOmega = gradOmega.boundaryField()[patchi];
        const deviceField<scalar>& pomega = omega.boundaryField()[patchi];
        deviceField<scalar>& pCDkOmega = CDkOmega.boundaryField()[patchi];

        std::visit
        (
            [
                alphaOmega2,
                &pgradk,
                &pgradOmega,
                &pomega,
                &pCDkOmega
            ]
            (const auto& exec)
            {
                exec.computeCDkOmegaExecutor
                (
                    alphaOmega2,
                    pgradk,
                    pgradOmega,
                    pomega,
                    pCDkOmega
                );
            },
            exec_
        );
    }

    const deviceVolScalarField F1(this->F1(CDkOmega));
    const deviceVolScalarField dTilda(this->dTilda(mag(devicefvc::grad(U)()), CDES(F1)));
    const deviceVolScalarField lengthScaleRAS(this->lengthScaleRAS());
    tmp<deviceVolScalarField> result = tmp<deviceVolScalarField>::New
    (
        IOobject::scopedName("DES", "LESRegion"),
        k.mesh(),
        Zero
    );

    // Internal field
    const deviceField<scalar>& idTilda = dTilda.internalField();
    const deviceField<scalar>& ilengthScaleRAS = lengthScaleRAS.internalField();
    deviceField<scalar>& iresult = result.ref().internalField();

    std::visit
    (
        [
            &idTilda,
            &ilengthScaleRAS,
            &iresult
        ]
        (const auto& exec)
        {
            exec.computeNegdTMinusLSRASExecutor
            (
                idTilda,
                ilengthScaleRAS,
                iresult
            );
        },
        exec_
    );

    // Boundary patches
    for (label patchi = 0; patchi < result.ref().boundaryField().numPatches(); ++patchi)
    {
        const deviceField<scalar>& pdTilda = dTilda.boundaryField()[patchi];
        const deviceField<scalar>& plengthScaleRAS = lengthScaleRAS.boundaryField()[patchi];
        deviceField<scalar>& presult = result.ref().boundaryField()[patchi];

        std::visit
        (
            [
                &pdTilda,
                &plengthScaleRAS,
                &presult
            ]
            (const auto& exec)
            {
                exec.computeNegdTMinusLSRASExecutor
                (
                    pdTilda,
                    plengthScaleRAS,
                    presult
                );
            },
            exec_
        );
    }

    return result;
}


// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

} // End namespace LESModels
} // End namespace Foam

// ************************************************************************* //

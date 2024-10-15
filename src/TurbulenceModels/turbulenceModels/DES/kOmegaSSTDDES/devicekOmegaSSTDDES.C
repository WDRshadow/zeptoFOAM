/*---------------------------------------------------------------------------*\
-------------------------------------------------------------------------------
    Copyright (C) 2015 OpenFOAM Foundation
    Copyright (C) 2022 Upstream CFD GmbH
    Copyright (C) 2019, 2022 OpenCFD Ltd.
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

#include "devicekOmegaSSTDDES.H"
#include "deviceGeometricField.H"
#include "deviceGeometricFieldFunctions.H"

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

using deviceTurbModel = Foam::deviceIncompressibleTurbulenceModel<Foam::deviceTransportModel>;

#define makekOmegaSSTDDESExecutor(deviceModel, exec)           \
    template <> Foam::devicekOmegaSSTDDESExecutor              \
    Foam::LESModels::devicekOmegaSSTDDES<deviceModel>::exec_ = \
    Foam::exec();

#define makekOmegaSSTDDESExecutors(exec)             \
    makekOmegaSSTDDESExecutor(deviceTurbModel, exec)

#ifdef have_cuda
makekOmegaSSTDDESExecutors(cudakOmegaSSTDDESExecutor)
#else
makekOmegaSSTDDESExecutors(cpukOmegaSSTDDESExecutor)
#endif


namespace Foam
{
namespace LESModels
{

// * * * * * * * * * * * * Private Member Functions  * * * * * * * * * * * * //

template<class BasicTurbulenceModel>
tmp<deviceVolScalarField> devicekOmegaSSTDDES<BasicTurbulenceModel>::fd
(
    const deviceVolScalarField& magGradU
) const
{
    tmp<deviceVolScalarField> tr = this->r(this->nuEff(), magGradU);
    deviceVolScalarField& r = tr.ref();

    tmp<deviceVolScalarField> tffd
    (
        new deviceVolScalarField
        (
            "fd",
            magGradU.mesh()
        )
    );

    deviceVolScalarField& ffd = tffd.ref();

    scalar Cd1(this->Cd1_.value());
    scalar Cd2(this->Cd2_.value());

    std::visit([Cd1, Cd2, &r, &ffd](const auto& exec)
               { exec.fd(Cd1, Cd2, r, ffd); },
                 exec_);

    return tffd;
}


// * * * * * * * * * * * * Protected Member Functions  * * * * * * * * * * * //

template<class BasicTurbulenceModel>
tmp<deviceVolScalarField> devicekOmegaSSTDDES<BasicTurbulenceModel>::S2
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

        const scalar alphaOmega2(this->alphaOmega2_.value());

        const deviceVolScalarField CDkOmega
        (
            (2 * alphaOmega2) * (devicefvc::grad(k) & devicefvc::grad(omega)) / omega
            // (2*this->alphaOmega2_)*(fvc::grad(k) & fvc::grad(omega))/omega
        );

        const deviceVolScalarField F1(this->F1(CDkOmega));

        const deviceVolScalarField CDES(this->CDES(F1));
        const deviceVolScalarField Ssigma(this->Ssigma(gradU));

       const deviceVolScalarField lRAS(this->lengthScaleRAS());
       const deviceVolScalarField lLES(this->lengthScaleLES(CDES));

        S2 -=
            fd(mag(gradU))
            * fpos(lRAS - lLES)
            * (S2 - sqr(Ssigma));
    }

    return tS2;
}


template<class BasicTurbulenceModel>
tmp<deviceVolScalarField> devicekOmegaSSTDDES<BasicTurbulenceModel>::dTilda
(
    const deviceVolScalarField& magGradU,
    const deviceVolScalarField& CDES
) const
{
    const deviceVolScalarField lRAS(this->lengthScaleRAS());
    const deviceVolScalarField lLES(this->lengthScaleLES(CDES));
    const scalar l0(Zero);
    const scalar small(SMALL);

    return max
    (
        lRAS - fd(magGradU) * max(lRAS - lLES, l0),
        small
    );
}

template<class BasicTurbulenceModel>
tmp<deviceField<scalar>> devicekOmegaSSTDDES<BasicTurbulenceModel>::GbyNu0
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
tmp<deviceField<scalar>> devicekOmegaSSTDDES<BasicTurbulenceModel>::GbyNu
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
devicekOmegaSSTDDES<BasicTurbulenceModel>::devicekOmegaSSTDDES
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
    devicekOmegaSSTDES<BasicTurbulenceModel>
    (
        alpha,
        rho,
        U,
        alphaRhoPhi,
        phi,
        transport,
        propertiesName,
        type
    ),
    Cd1_
    (
        this->useSigma_
          ? dimensioned<scalar>::getOrAddToDict
            (
                "Cd1Sigma",
                this->coeffDict_,
                22
            )
          : dimensioned<scalar>::getOrAddToDict
            (
                "Cd1",
                this->coeffDict_,
                20
            )
    ),
    Cd2_
    (
        dimensioned<scalar>::getOrAddToDict
        (
            "Cd2",
            this->coeffDict_,
            3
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
bool devicekOmegaSSTDDES<BasicTurbulenceModel>::read()
{
    if (devicekOmegaSSTDES<BasicTurbulenceModel>::read())
    {
        Cd1_.readIfPresent(this->coeffDict());
        Cd2_.readIfPresent(this->coeffDict());

        return true;
    }

    return false;
}


template<class BasicTurbulenceModel>
tmp<deviceVolScalarField> devicekOmegaSSTDDES<BasicTurbulenceModel>::fd() const
{
    return fd(mag(devicefvc::grad(this->U_).ref()));
}


// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

} // End namespace LESModels
} // End namespace Foam

// ************************************************************************* //

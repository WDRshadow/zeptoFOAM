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

// Sample executor call
/* std::visit([&otherArguments](const auto& exec)
               { exec.FunctionName(otherArguments); },
                 exec_); */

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
    /* return 1 - tanh(pow(Cd1_*this->r(this->nuEff(), magGradU), Cd2_)); */
    return tmp<deviceVolScalarField>::New("TMP", magGradU.mesh(), Zero); // WIP: Remove when finished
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
        const deviceVolScalarField Ssigma(this->Ssigma(gradU));

        S2 -=
            fd(mag(gradU))
           *pos(this->lengthScaleRAS() - this->lengthScaleLES(CDES))
           *(S2 - sqr(Ssigma));
    } */

    return tS2;
}


template<class BasicTurbulenceModel>
tmp<deviceVolScalarField> devicekOmegaSSTDDES<BasicTurbulenceModel>::dTilda
(
    const deviceVolScalarField& magGradU,
    const deviceVolScalarField& CDES
) const
{
    /* const deviceVolScalarField lRAS(this->lengthScaleRAS());
    const deviceVolScalarField lLES(this->lengthScaleLES(CDES));
    const scalar l0(dimLength, Zero);

    return max
    (
        lRAS - fd(magGradU)*max(lRAS - lLES, l0),
        scalar("small", dimLength, SMALL)
    ); */
    return tmp<deviceVolScalarField>::New("TMP", CDES.mesh(), Zero); // WIP: Remove when finished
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
    /* return fd(mag(fvc::grad(this->U_))); */
    return tmp<deviceVolScalarField>::New("TMP", this->mesh_, Zero); // WIP: Remove when finished
}


// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

} // End namespace LESModels
} // End namespace Foam

// ************************************************************************* //

/*---------------------------------------------------------------------------*\
-------------------------------------------------------------------------------
    Copyright (C) 2012-2015 OpenFOAM Foundation
    Copyright (C) 2022 Upstream CFD GmbH
    Copyright (C) 2022 OpenCFD Ltd.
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

#include "deviceDESModel.H"

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

using deviceTurbModel = Foam::deviceIncompressibleTurbulenceModel<Foam::deviceTransportModel>;

#define makeDESModelExecutor(deviceModel, exec)           \
    template <> Foam::deviceDESModelExecutor              \
    Foam::LESModels::deviceDESModel<deviceModel>::exec_ = \
    Foam::exec();

#define makeDESModelExecutors(exec)             \
    makeDESModelExecutor(deviceTurbModel, exec)

#ifdef have_cuda
makeDESModelExecutors(cudaDESModelExecutor)
#else
makeDESModelExecutors(cpuDESModelExecutor)
#endif

namespace Foam
{
namespace LESModels
{

// * * * * * * * * * * * * * * * Constructor * * * * * * * * * * * * * * * * //

template<class BasicTurbulenceModel>
deviceDESModel<BasicTurbulenceModel>::deviceDESModel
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
    Ctrans_(dimless, Zero)
{
    // Note: Ctrans is model-specific and initialised in derived classes
}


// * * * * * * * * * * * * * * * Member Functions  * * * * * * * * * * * * * //

template<class BasicTurbulenceModel>
bool deviceDESModel<BasicTurbulenceModel>::read()
{
    if (deviceLESeddyViscosity<BasicTurbulenceModel>::read())
    {
        Ctrans_.readIfPresent(this->coeffDict());

        return true;
    }

    return false;
}


template<class BasicTurbulenceModel>
tmp<deviceVolScalarField> deviceDESModel<BasicTurbulenceModel>::Ssigma
(
    const deviceVolTensorField& gradU,
    const dimensionedScalar& coeff
)
{
    // Limiter
    tmp<deviceVolScalarField> tresult = tmp<deviceVolScalarField>::New("Ssigma", gradU.mesh(), Zero);
    deviceVolScalarField& result = tresult.ref();

    const deviceField<tensor>& igradU = gradU.internalField();
    deviceField<scalar>& iresult = result.internalField();
    const scalar& coeffVal = coeff.value();

    std::visit
    (
        [
            coeffVal,
            &igradU,
            &iresult
        ]
        (const auto& exec)
        {
            exec.SsigmaExecutor
            (
                coeffVal,
                igradU,
                iresult
            );
        },
        exec_
    );

    for (label patchi = 0; patchi < gradU.boundaryField().numPatches(); ++patchi)
    {
        const deviceField<tensor>& pgradU = gradU.boundaryField()[patchi];
        deviceField<scalar>& presult = result.boundaryField()[patchi];

        std::visit
        (
            [
                coeffVal,
                &pgradU,
                &presult
            ]
            (const auto& exec)
            {
                exec.SsigmaExecutor
                (
                    coeffVal,
                    pgradU,
                    presult
                );
            },
            exec_
        );

    }

    return tresult;
}


template<class BasicTurbulenceModel>
tmp<deviceVolScalarField> deviceDESModel<BasicTurbulenceModel>::Ssigma
(
    const deviceVolTensorField& gradU
) const
{
    return Ssigma(gradU, Ctrans_);
}


template<class BasicTurbulenceModel>
tmp<deviceVolScalarField> deviceDESModel<BasicTurbulenceModel>::fd() const
{
    return tmp<deviceVolScalarField>::New
    (
        "fd",
        this->mesh_,
        Zero
    );
}


// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

} // End namespace LESModels
} // End namespace Foam

// ************************************************************************* //

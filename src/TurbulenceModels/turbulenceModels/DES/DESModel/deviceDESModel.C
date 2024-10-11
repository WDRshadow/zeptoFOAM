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

// Sample executor call
/* std::visit([&otherArguments](const auto& exec)
               { exec.FunctionName(otherArguments); },
                 exec_); */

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
    const dimensionedScalar eps0(dimless, SMALL);
    const dimensionedScalar eps2(dimless/sqr(dimTime), SMALL);
    const dimensionedScalar eps4(dimless/pow4(dimTime), SMALL);
    const dimensionedScalar max2(dimless/sqr(dimTime), GREAT);
    const dimensionedTensor maxTen2
    (
        dimless/sqr(dimTime),
        tensor::max
    );
    const dimensionedTensor minTen2
    (
        dimless/sqr(dimTime),
        tensor::min
    );

    /* const deviceVolTensorField G(max(min(gradU.T() & gradU, maxTen2), minTen2));

    // Tensor invariants
    const deviceVolScalarField I1(tr(G));
    const deviceVolScalarField I2(0.5*(sqr(I1) - tr(G & G)));
    tmp<deviceVolScalarField> tI3 = det(G);

    const deviceVolScalarField alpha1(max(sqr(I1)/9.0 - I2/3.0, eps4));

    tmp<deviceVolScalarField> talpha2 =
        pow3(min(I1, max2))/27.0 - I1*I2/6.0 + 0.5*tI3;

    const deviceVolScalarField alpha3
    (
        1.0/3.0
       *acos
        (
            max
            (
                scalar(-1) + eps0,
                min(scalar(1) - eps0, talpha2/pow(alpha1, 3.0/2.0))
            )
        )
    );

    const scalar piBy3 = constant::mathematical::pi/3.0;
    const deviceVolScalarField sigma1
    (
        sqrt(max(I1/3.0 + 2.0*sqrt(alpha1)*cos(alpha3), eps2))
    );
    const deviceVolScalarField sigma2
    (
        sqrt(max(I1/3.0 - 2.0*sqrt(alpha1)*cos(piBy3 + alpha3), eps2))
    );
    const deviceVolScalarField sigma3
    (
        sqrt(max(I1/3.0 - 2.0*sqrt(alpha1)*cos(piBy3 - alpha3), eps2))
    );

    return
        coeff
       *sigma3
       *(sigma1 - sigma2)
       *(sigma2 - sigma3)
       /max(sqr(sigma1), eps2); */
    return tmp<deviceVolScalarField>::New("TMP", gradU.mesh(), Zero); // WIP: Remove when finished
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

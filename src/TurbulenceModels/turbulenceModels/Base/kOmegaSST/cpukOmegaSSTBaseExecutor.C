/*---------------------------------------------------------------------------*\
-------------------------------------------------------------------------------
    Copyright (C) 2023-2024 CINECA
    Copyright (C) 2015-2017 OpenFOAM Foundation
    Copyright (C) 2019-2023 OpenCFD Ltd.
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

#include "cpukOmegaSSTBaseExecutor.H"
#include "geometricOneField.H"
#include "deviceGeometricField.H"

// * * * * * * * * * * * * Public Member Functions * * * * * * * * * * * * * //

template <class rhoField>
void Foam::cpukOmegaSSTBaseExecutor::F1
(
    scalar betaStar,
    const deviceVolScalarField &cdkOmega,
    const deviceVolScalarField &k,
    const deviceVolScalarField &mu,
    const deviceVolScalarField &omega,
    const deviceVolScalarField &y,
    const rhoField &rho,
    scalar alphaOmega2,
    tmp<deviceVolScalarField> F1result
) const
{
    if (typeid(rho) == typeid(geometricOneField))
    {
        label size = F1result().internalField().size();
        const scalar* const __restrict__ cdkOmegaPtr = cdkOmega.internalField().cdata();
        const scalar* const __restrict__ kPtr = k.internalField().cdata();
        const scalar* const __restrict__ muPtr = mu.internalField().cdata();
        const scalar* const __restrict__ omegaPtr = omega.internalField().cdata();
        const scalar* const __restrict__ yPtr = y.internalField().cdata();
        scalar* const __restrict__ F1resultPtr = F1result.ref().internalField().data();
        for (label ti = 0; ti < size; ++ti)
        {
            F1resultPtr[ti] = tanh(pow(
                min
                (
                    min
                    (
                        max
                        (
                            (1.0/betaStar)*sqrt(kPtr[ti])/(omegaPtr[ti]*yPtr[ti]),
                            500.0*muPtr[ti]/(yPtr[ti]*yPtr[ti]*omegaPtr[ti])
                        ),
                        4*alphaOmega2*kPtr[ti]/(max(cdkOmegaPtr[ti],1.0e-10)*yPtr[ti]*yPtr[ti])
                    ),
                    10.0
                )
            ,4));
        }
        const label numPatches = F1result.cref().boundaryField().numPatches();
        for (label patchi = 0; patchi < numPatches; patchi++)
        {
            size = F1result.cref().boundaryField()[patchi].size();
            const scalar* const __restrict__ cdkOmegaPtr = cdkOmega.boundaryField()[patchi].cdata();
            const scalar* const __restrict__ kPtr = k.boundaryField()[patchi].cdata();
            const scalar* const __restrict__ muPtr = mu.boundaryField()[patchi].cdata();
            const scalar* const __restrict__ omegaPtr = omega.boundaryField()[patchi].cdata();
            const scalar* const __restrict__ yPtr = y.boundaryField()[patchi].cdata();
            scalar* const __restrict__ F1resultPtr = F1result.ref().boundaryField()[patchi].data();
            for (label ti = 0; ti < size; ++ti)
            {
                F1resultPtr[ti] = tanh(pow(
                    min
                    (
                        min
                        (
                            max
                            (
                                (1.0/betaStar)*sqrt(kPtr[ti])/(omegaPtr[ti]*yPtr[ti]),
                                500.0*muPtr[ti]/(yPtr[ti]*yPtr[ti]*omegaPtr[ti])
                            ),
                            4*alphaOmega2*kPtr[ti]/(max(cdkOmegaPtr[ti],1.0e-10)*yPtr[ti]*yPtr[ti])
                        ),
                        10.0
                    )
                ,4));
            }
        }
    }
    else
    {
        Info << "Compressible case" << endl;
        NotImplemented;
    }
    return;
}

template <class rhoField>
void Foam::cpukOmegaSSTBaseExecutor::F2
(
    scalar betaStar,
    const deviceVolScalarField &k,
    const deviceVolScalarField &mu,
    const deviceVolScalarField &omega,
    const deviceVolScalarField &y,
    const rhoField &rho,
    tmp<deviceVolScalarField> F2result
) const
{
    if (typeid(rho) == typeid(geometricOneField))
    {
        label size = F2result().internalField().size();
        const scalar* const __restrict__ kPtr = k.internalField().cdata();
        const scalar* const __restrict__ muPtr = mu.internalField().cdata();
        const scalar* const __restrict__ omegaPtr = omega.internalField().cdata();
        const scalar* const __restrict__ yPtr = y.internalField().cdata();
        scalar* const __restrict__ F2resultPtr = F2result.ref().internalField().data();
        for (label ti = 0; ti < size; ++ti)
        {
            F2resultPtr[ti] = tanh(pow(
                min
                (
                    max
                    (
                        (2.0/betaStar)*sqrt(kPtr[ti])/(omegaPtr[ti]*yPtr[ti]),
                        500.0*muPtr[ti]/(yPtr[ti]*yPtr[ti]*omegaPtr[ti])
                    ),
                    100.0
                )
            ,2));
        }
        const label numPatches = F2result.cref().boundaryField().numPatches();
        for (label patchi = 0; patchi < numPatches; patchi++)
        {
            size = F2result.cref().boundaryField()[patchi].size();
            const scalar* const __restrict__ kPtr = k.boundaryField()[patchi].cdata();
            const scalar* const __restrict__ muPtr = mu.boundaryField()[patchi].cdata();
            const scalar* const __restrict__ omegaPtr = omega.boundaryField()[patchi].cdata();
            const scalar* const __restrict__ yPtr = y.boundaryField()[patchi].cdata();
            scalar* const __restrict__ F2resultPtr = F2result.ref().boundaryField()[patchi].data();
            for (label ti = 0; ti < size; ++ti)
            {
                F2resultPtr[ti] = tanh(pow(
                    min
                    (
                        max
                        (
                            (2.0/betaStar)*sqrt(kPtr[ti])/(omegaPtr[ti]*yPtr[ti]),
                            500.0*muPtr[ti]/(yPtr[ti]*yPtr[ti]*omegaPtr[ti])
                        ),
                        100.0
                    )
                ,2));
            }
        }
    }
    else
    {
        Info << "Compressible case" << endl;
        NotImplemented;
    }
    return;
}

template <class rhoField>
void Foam::cpukOmegaSSTBaseExecutor::F3
(
    const deviceVolScalarField &mu,
    const deviceVolScalarField &omega,
    const deviceVolScalarField &y,
    const rhoField &rho,
    tmp<deviceVolScalarField> F3result
) const
{
    if (typeid(rho) == typeid(geometricOneField))
    {
        label size = F3result().internalField().size();
        const scalar* const __restrict__ muPtr = mu.internalField().cdata();
        const scalar* const __restrict__ omegaPtr = omega.internalField().cdata();
        const scalar* const __restrict__ yPtr = y.internalField().cdata();
        scalar* const __restrict__ F3resultPtr = F3result.ref().internalField().data();
        for (label ti = 0; ti < size; ++ti)
        {
            F3resultPtr[ti] = 1 - tanh(pow(
                min
                (
                    150.0*muPtr[ti]/(yPtr[ti]*yPtr[ti]*omegaPtr[ti]),
                    10.0
                )
            ,4));
        }
        const label numPatches = F3result.cref().boundaryField().numPatches();
        for (label patchi = 0; patchi < numPatches; patchi++)
        {
            size = F3result.cref().boundaryField()[patchi].size();
            const scalar* const __restrict__ muPtr = mu.boundaryField()[patchi].cdata();
            const scalar* const __restrict__ omegaPtr = omega.boundaryField()[patchi].cdata();
            const scalar* const __restrict__ yPtr = y.boundaryField()[patchi].cdata();
            scalar* const __restrict__ F3resultPtr = F3result.ref().boundaryField()[patchi].data();
            for(int ti = 0; ti < size; ++ti)
            {
                F3resultPtr[ti] = 1 - tanh(pow(
                    min
                    (
                        150.0*muPtr[ti]/(yPtr[ti]*yPtr[ti]*omegaPtr[ti]),
                        10.0
                    )
                ,4));
            }
        }
    }
    else
    {
        Info << "Compressible case" << endl;
        NotImplemented;
    }
    return;
}

void Foam::cpukOmegaSSTBaseExecutor::S2
(
    const deviceVolTensorField &gradU,
    tmp<deviceVolScalarField> S2result
) const
{
    label size = gradU.internalField().size();
    const tensor* const __restrict__ gradUPtr = gradU.internalField().cdata();
    scalar* const __restrict__ S2resultPtr = S2result.ref().internalField().data();
    for (label ti = 0; ti < size; ++ti)
    {
        S2resultPtr[ti] = 2*(pow(gradUPtr[ti][0], 2)
                        + 2*pow(0.5*(gradUPtr[ti][1] + gradUPtr[ti][3]), 2)
                        + 2*pow(0.5*(gradUPtr[ti][2] + gradUPtr[ti][6]), 2)
                        +   pow(gradUPtr[ti][4], 2)
                        + 2*pow(0.5*(gradUPtr[ti][5] + gradUPtr[ti][7]), 2)
                        +   pow(gradUPtr[ti][8], 2));
    }
    const label numPatches = gradU.boundaryField().numPatches();
    for (label patchi = 0; patchi < numPatches; patchi++)
    {
        size = gradU.boundaryField()[patchi].size();
        const tensor* const __restrict__ gradUPtr = gradU.boundaryField()[patchi].cdata();
        scalar* const __restrict__ S2resultPtr = S2result.ref().boundaryField()[patchi].data();
        for (label ti = 0; ti < size; ++ti)
        {
            S2resultPtr[ti] = 2*(pow(gradUPtr[ti][0], 2)
                            + 2*pow(0.5*(gradUPtr[ti][1] + gradUPtr[ti][3]), 2)
                            + 2*pow(0.5*(gradUPtr[ti][2] + gradUPtr[ti][6]), 2)
                            +   pow(gradUPtr[ti][4], 2)
                            + 2*pow(0.5*(gradUPtr[ti][5] + gradUPtr[ti][7]), 2)
                            +   pow(gradUPtr[ti][8], 2));
        }
    }
    return;
}

void Foam::cpukOmegaSSTBaseExecutor::GbyNu0
(
    const deviceVolTensorField &gradU,
    tmp<deviceScalarField> GbyNu0result
) const
{
    label size = gradU.internalField().size();
    const tensor* const __restrict__ gradUPtr = gradU.internalField().cdata();
    scalar* const __restrict__ resultPtr = GbyNu0result.ref().data();
    for (label ti = 0; ti < size; ++ti)
    {
        scalar sph = 2.0*(gradUPtr[ti][0] + gradUPtr[ti][4] + gradUPtr[ti][8])/3.0;
        resultPtr[ti] = gradUPtr[ti][0] * (2*gradUPtr[ti][0] - sph) +
                        gradUPtr[ti][1] * (gradUPtr[ti][1] + gradUPtr[ti][3]) +
                        gradUPtr[ti][2] * (gradUPtr[ti][2] + gradUPtr[ti][6]) +
                        gradUPtr[ti][3] * (gradUPtr[ti][3] + gradUPtr[ti][1]) +
                        gradUPtr[ti][4] * (2*gradUPtr[ti][4] - sph) +
                        gradUPtr[ti][5] * (gradUPtr[ti][5] + gradUPtr[ti][7]) +
                        gradUPtr[ti][6] * (gradUPtr[ti][6] + gradUPtr[ti][2]) +
                        gradUPtr[ti][7] * (gradUPtr[ti][7] + gradUPtr[ti][5]) +
                        gradUPtr[ti][8] * (2*gradUPtr[ti][8] - sph);
    }
    return;
}

void Foam::cpukOmegaSSTBaseExecutor::GbyNu
(
    const deviceScalarField &GbyNu0,
    const deviceScalarField &F2,
    const deviceScalarField &S2,
    const deviceVolScalarField &omega,
    scalar a1,
    scalar b1,
    scalar c1,
    scalar betaStar,
    tmp<deviceScalarField> GbyNuresult
) const
{
    label size = GbyNu0.size();
    const scalar* const __restrict__ GbyNu0Ptr = GbyNu0.cdata();
    const scalar* const __restrict__ F2Ptr = F2.cdata();
    const scalar* const __restrict__ S2Ptr = S2.cdata();
    const scalar* const __restrict__ omegaPtr = omega.internalField().cdata();
    scalar* const __restrict__ resultPtr = GbyNuresult.ref().data();
    for (label ti = 0; ti < size; ++ti)
    {
        resultPtr[ti] = min(GbyNu0Ptr[ti],
                        (c1/a1)*betaStar*omegaPtr[ti]*max(a1*omegaPtr[ti],b1*F2Ptr[ti]*sqrt(S2Ptr[ti])));
    }
    return;
}

// * * * * * * * * * * * * * Explicit instantiations  * * * * * * * * * * * //

template void Foam::cpukOmegaSSTBaseExecutor::F1<Foam::geometricOneField>(
    Foam::scalar betaStar,
    const Foam::deviceVolScalarField &cdkOmega,
    const Foam::deviceVolScalarField &k,
    const Foam::deviceVolScalarField &mu,
    const Foam::deviceVolScalarField &omega,
    const Foam::deviceVolScalarField &y,
    const Foam::geometricOneField &rho,
    Foam::scalar alphaOmega2,
    Foam::tmp<Foam::deviceVolScalarField> F1result) const;

template void Foam::cpukOmegaSSTBaseExecutor::F2<Foam::geometricOneField>(
    Foam::scalar betaStar,
    const Foam::deviceVolScalarField &k,
    const Foam::deviceVolScalarField &mu,
    const Foam::deviceVolScalarField &omega,
    const Foam::deviceVolScalarField &y,
    const Foam::geometricOneField &rho,
    Foam::tmp<Foam::deviceVolScalarField> F2result) const;

template void Foam::cpukOmegaSSTBaseExecutor::F3<Foam::geometricOneField>(
    const Foam::deviceVolScalarField &mu,
    const Foam::deviceVolScalarField &omega,
    const Foam::deviceVolScalarField &y,
    const Foam::geometricOneField &rho,
    Foam::tmp<Foam::deviceVolScalarField> F3result) const;

// ************************************************************************* //

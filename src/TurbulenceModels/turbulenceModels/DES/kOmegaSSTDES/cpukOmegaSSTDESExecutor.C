/*---------------------------------------------------------------------------*-------------------------------------------------------------------------------
    Copyright (C) 2023-2024 CINECA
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

#include "cpukOmegaSSTDESExecutor.H"

// * * * * * * * * * * * * Public Member Functions * * * * * * * * * * * * * //

void Foam::cpukOmegaSSTDESExecutor::correctNutExecutor
(
    const deviceField<tensor>& gradU,
    deviceField<scalar>& S2
) const
{
    const tensor * const __restrict__ gradUPtr = gradU.begin();
    scalar * const __restrict__ S2Ptr = S2.begin();

    const label size = S2.size();
    for (label celli = 0; celli < size; ++celli)
    {
        S2[celli] = 2*magSqr(symm(gradU[celli]));
    }

    return;
}

void Foam::cpukOmegaSSTDESExecutor::rExecutor
(
    const scalar kappa,
    const deviceField<scalar>& nur,
    const deviceField<scalar>& magGradU,
    const deviceField<scalar>& y,
    deviceField<scalar>& tr
) const
{
    const scalar eps = SMALL;

    const scalar * const __restrict__ nurPtr = nur.begin();
    const scalar * const __restrict__ magGradUPtr = magGradU.begin();
    const scalar * const __restrict__ yPtr = y.begin();
    scalar * const __restrict__ trPtr = tr.begin();

    const label size = tr.size();
    for (label celli = 0; celli < size; ++celli)
    {
        trPtr[celli] = min(nurPtr[celli]/(max(magGradUPtr[celli], eps)*sqr(kappa*yPtr[celli])), scalar(10));
    }

    return;
}

void Foam::cpukOmegaSSTDESExecutor::computeCDkOmegaExecutor
(
    const scalar alphaOmega2,
    const deviceField<vector>& gradk,
    const deviceField<vector>& gradOmega,
    const deviceField<scalar>& omega,
    deviceField<scalar>& CDkOmega
) const
{
    const vector * const __restrict__ gradkPtr = gradk.begin();
    const vector * const __restrict__ gradOmegaPtr = gradOmega.begin();
    const scalar * const __restrict__ omegaPtr = omega.begin();
    scalar * const __restrict__ CDkOmegaPtr = CDkOmega.begin();

    const label size = CDkOmega.size();
    for (label celli = 0; celli < size; ++celli)
    {
        CDkOmegaPtr[celli] = (2*alphaOmega2)*(gradkPtr[celli] & gradOmegaPtr[celli])/omegaPtr[celli];
    }

    return;
}

void Foam::cpukOmegaSSTDESExecutor::computeS2Executor
(
    const deviceField<scalar>& dTilda,
    const deviceField<scalar>& lengthScaleRAS,
    const deviceField<scalar>& Ssigma,
    deviceField<scalar>& S2
) const
{
    const scalar * const __restrict__ dTildaPtr = dTilda.begin();
    const scalar * const __restrict__ lengthScaleRASPtr = lengthScaleRAS.begin();
    const scalar * const __restrict__ SsigmaPtr = Ssigma.begin();
    scalar * const __restrict__ S2Ptr = S2.begin();

    const label size = S2.size();
    for (label celli = 0; celli < size; ++celli)
    {
        const scalar posdTildaMinusLSRAS = pos(dTildaPtr[celli] - lengthScaleRASPtr[celli]);
        S2Ptr[celli] = posdTildaMinusLSRAS*S2Ptr[celli]
            + (scalar(1) - posdTildaMinusLSRAS)*(SsigmaPtr[celli]*SsigmaPtr[celli]);
    }

    return;
}

void Foam::cpukOmegaSSTDESExecutor::computeNegdTMinusLSRASExecutor
(
    const deviceField<scalar>& dTilda,
    const deviceField<scalar>& lengthScaleRAS,
    deviceField<scalar>& result
) const
{
    const scalar * const __restrict__ dTildaPtr = dTilda.begin();
    const scalar * const __restrict__ lengthScaleRASPtr = lengthScaleRAS.begin();
    scalar * const __restrict__ resultPtr = result.begin();

    const label size = result.size();
    for (label celli = 0; celli < size; ++celli)
    {
        resultPtr[celli] = neg(dTildaPtr[celli] - lengthScaleRASPtr[celli]);
    }

    return;
}

// * * * * * * * * * * * * * Explicit instantiations  * * * * * * * * * * * //

// ************************************************************************* //


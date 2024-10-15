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

#include "cpuDESModelExecutor.H"
#include "mathematicalConstants.H"

// * * * * * * * * * * * * Public Member Functions * * * * * * * * * * * * * //

void Foam::cpuDESModelExecutor::SsigmaExecutor
(
    const scalar coeff,
    const deviceField<tensor>& gradU,
    deviceField<scalar>& result
) const
{
    const label size = gradU.size();
    const scalar eps0 = SMALL;
    const scalar max2 = GREAT;
    const tensor maxTen2 = tensor::max;
    const tensor minTen2 = tensor::min;

    const tensor * const __restrict__ gradUPtr = gradU.begin();
    scalar * const __restrict__ resultPtr = result.begin();

    for (label celli = 0; celli < size; ++celli)
    {
        tensor G = max(min(gradUPtr[celli].T() & gradUPtr[celli], maxTen2), minTen2);

        // Tensor invariants
        const scalar I1 = tr(G) ;
        const scalar I2 = 0.5*(sqr(I1) - tr(G & G));
        const scalar I3 = det(G);

        const scalar alpha1 = max(sqr(I1)/9.0 - I2/3.0, eps0);
        const scalar alpha2 = pow3(min(I1, max2))/27.0 - I1*I2/6.0 + 0.5*I3;
        const scalar alpha3 = (1.0/3.0)*acos(max(scalar(-1) + eps0,
                                min(scalar(1) - eps0, alpha2/pow(alpha1, 3.0/2.0))));

        const scalar piBy3 = constant::mathematical::pi/3.0;
        const scalar sigma1 = sqrt(max(I1/3.0 + 2.0*sqrt(alpha1)*cos(alpha3), eps0));
        const scalar sigma2 = sqrt(max(I1/3.0 - 2.0*sqrt(alpha1)*cos(piBy3 + alpha3), eps0));
        const scalar sigma3 = sqrt(max(I1/3.0 - 2.0*sqrt(alpha1)*cos(piBy3 - alpha3), eps0));

        resultPtr[celli] = coeff*sigma3*(sigma1 - sigma2)*(sigma2 - sigma3)
                            /max(sqr(sigma1), eps0);
    }

    return;
}

// * * * * * * * * * * * * * Explicit instantiations  * * * * * * * * * * * //

// ************************************************************************* //


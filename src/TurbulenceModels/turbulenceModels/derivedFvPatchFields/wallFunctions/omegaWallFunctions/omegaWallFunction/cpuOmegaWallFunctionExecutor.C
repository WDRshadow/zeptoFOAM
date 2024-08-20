/*---------------------------------------------------------------------------*\
    Copyright (C) 2011-2016 OpenFOAM Foundation
    Copyright (C) 2019-2022 OpenCFD Ltd.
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

#include "cpuOmegaWallFunctionExecutor.H"

// * * * * * * * * * * * * Public Member Functions * * * * * * * * * * * * * //

void Foam::cpuOmegaWallFunctionExecutor::weightsComputation
(
    const deviceField<label>&   faceCells,
          deviceField<scalar>&  weights
) const
{
    for(label facei=0; facei<faceCells.size(); ++facei)
    {
        ++weights[faceCells[facei]];
    }
}


void Foam::cpuOmegaWallFunctionExecutor::applyZeroGradientCond
(
    const deviceField<label>& faceCells,
    const deviceField<scalar>& omega,
          devicePatchField<scalar>& omegaPatch
) const
{
    for(label facei=0; facei<faceCells.size(); ++facei)
    {
        omegaPatch[facei] = omega[faceCells[facei]];
    }
}


void Foam::cpuOmegaWallFunctionExecutor::calculateOmegaStepWise
(
    const deviceField<label>&  faceCells,
    const deviceField<scalar>& k,
    const deviceField<scalar>& nuw,
    const deviceField<scalar>& cornerWeights,
    const deviceField<scalar>& y,
          deviceField<scalar>& omega0,
    const scalar               Cmu25,
    const scalar               beta1,
    const scalar               kappa,
    const scalar               yPlusLam
) const
{
    // forAll(nutw, facei)
    for(label facei=0; facei<faceCells.size(); ++facei)
    {
        const label celli = faceCells[facei];
        const scalar yPlus = Cmu25*y[facei]*sqrt(k[celli])/nuw[facei];
        const scalar w = cornerWeights[facei];

        // Contribution from the viscous sublayer
        const scalar omegaVis = 6.0*nuw[facei]/(beta1*sqr(y[facei]));

        // Contribution from the inertial sublayer
        const scalar omegaLog = sqrt(k[celli])/(Cmu25*kappa*y[facei]);

        if (yPlus > yPlusLam)
        {
            omega0[celli] += w*omegaLog;
        }
        else
        {
            omega0[celli] += w*omegaVis;
        }
    }
}


void Foam::cpuOmegaWallFunctionExecutor::calculateOmegaBinomial
(
    const deviceField<label>&  faceCells,
    const deviceField<scalar>& k,
    const deviceField<scalar>& nuw,
    const deviceField<scalar>& cornerWeights,
    const deviceField<scalar>& y,
          deviceField<scalar>& omega0,
    const scalar               Cmu25,
    const scalar               beta1,
    const scalar               kappa,
    const scalar               yPlusLam,
    const scalar               n
) const
{
    for(label facei=0; facei<faceCells.size(); ++facei)
    {
        const label celli = faceCells[facei];
        const scalar yPlus = Cmu25*y[facei]*sqrt(k[celli])/nuw[facei];
        const scalar w = cornerWeights[facei];

        // Contribution from the viscous sublayer
        const scalar omegaVis = 6.0*nuw[facei]/(beta1*sqr(y[facei]));

        // Contribution from the inertial sublayer
        const scalar omegaLog = sqrt(k[celli])/(Cmu25*kappa*y[facei]);

        omega0[celli] += w*pow(pow(omegaVis, n) + pow(omegaLog, n), scalar(1)/n);
    }
}


void Foam::cpuOmegaWallFunctionExecutor::calculateOmegaMax
(
    const deviceField<label>&  faceCells,
    const deviceField<scalar>& k,
    const deviceField<scalar>& nuw,
    const deviceField<scalar>& cornerWeights,
    const deviceField<scalar>& y,
          deviceField<scalar>& omega0,
    const scalar               Cmu25,
    const scalar               beta1,
    const scalar               kappa,
    const scalar               yPlusLam
) const
{
    for(label facei=0; facei<faceCells.size(); ++facei)
    {
        const label celli = faceCells[facei];
        const scalar yPlus = Cmu25*y[facei]*sqrt(k[celli])/nuw[facei];
        const scalar w = cornerWeights[facei];

        // Contribution from the viscous sublayer
        const scalar omegaVis = 6.0*nuw[facei]/(beta1*sqr(y[facei]));

        // Contribution from the inertial sublayer
        const scalar omegaLog = sqrt(k[celli])/(Cmu25*kappa*y[facei]);

        // (PH:Eq. 27)
        omega0[celli] += max(omegaVis, omegaLog);
    }
}


void Foam::cpuOmegaWallFunctionExecutor::calculateOmegaExponential
(
    const deviceField<label>&  faceCells,
    const deviceField<scalar>& k,
    const deviceField<scalar>& nuw,
    const deviceField<scalar>& cornerWeights,
    const deviceField<scalar>& y,
          deviceField<scalar>& omega0,
    const scalar               Cmu25,
    const scalar               beta1,
    const scalar               kappa,
    const scalar               yPlusLam
) const
{
    for(label facei=0; facei<faceCells.size(); ++facei)
    {
        const label celli = faceCells[facei];
        const scalar yPlus = Cmu25*y[facei]*sqrt(k[celli])/nuw[facei];
        const scalar w = cornerWeights[facei];

        // Contribution from the viscous sublayer
        const scalar omegaVis = 6.0*nuw[facei]/(beta1*sqr(y[facei]));

        // Contribution from the inertial sublayer
        const scalar omegaLog = sqrt(k[celli])/(Cmu25*kappa*y[facei]);

        // (PH:Eq. 31)
        const scalar Gamma = 0.01*pow4(yPlus)/(1 + 5*yPlus);
        const scalar invGamma = scalar(1)/(Gamma + ROOTVSMALL);

        omega0[celli] += w*(omegaVis*exp(-Gamma) + omegaLog*exp(-invGamma));
    }
}


void Foam::cpuOmegaWallFunctionExecutor::calculateOmegaTanh
(
    const deviceField<label>&  faceCells,
    const deviceField<scalar>& k,
    const deviceField<scalar>& nuw,
    const deviceField<scalar>& cornerWeights,
    const deviceField<scalar>& y,
          deviceField<scalar>& omega0,
    const scalar               Cmu25,
    const scalar               beta1,
    const scalar               kappa,
    const scalar               yPlusLam
) const
{
    for(label facei=0; facei<faceCells.size(); ++facei)
    {
        const label celli = faceCells[facei];
        const scalar yPlus = Cmu25*y[facei]*sqrt(k[celli])/nuw[facei];
        const scalar w = cornerWeights[facei];

        // Contribution from the viscous sublayer
        const scalar omegaVis = 6.0*nuw[facei]/(beta1*sqr(y[facei]));

        // Contribution from the inertial sublayer
        const scalar omegaLog = sqrt(k[celli])/(Cmu25*kappa*y[facei]);

        // (KAS:Eqs. 33-34)
        const scalar phiTanh = tanh(pow4(0.1*yPlus));
        const scalar b1 = omegaVis + omegaLog;
        const scalar b2 = pow(pow(omegaVis, 1.2) + pow(omegaLog, 1.2), 1.0/1.2);

        omega0[celli] += phiTanh*b1 + (1 - phiTanh)*b2;
    }
}


void Foam::cpuOmegaWallFunctionExecutor::calculateG
(
    const deviceField<label>&  faceCells,
    const deviceField<scalar>& k,
    const deviceField<scalar>& nuw,
    const deviceField<scalar>& nutw,
    const deviceField<scalar>& cornerWeights,
    const deviceField<scalar>& y,
    const deviceField<scalar>& magGradUw,
            deviceField<scalar>& G0,
    const scalar               Cmu25,
    const scalar               beta1,
    const scalar               kappa,
    const scalar               yPlusLam,
    const bool                 blenderNotStepWise
) const
{
    for(label facei=0; facei<faceCells.size(); ++facei)
    {
        const label celli = faceCells[facei];
        const scalar yPlus = Cmu25*y[facei]*sqrt(k[celli])/nuw[facei];
        const scalar w = cornerWeights[facei];

        // Contribution from the viscous sublayer
        const scalar omegaVis = 6.0*nuw[facei]/(beta1*sqr(y[facei]));

        // Contribution from the inertial sublayer
        const scalar omegaLog = sqrt(k[celli])/(Cmu25*kappa*y[facei]);

        if(blenderNotStepWise || yPlus > yPlusLam)
        {
            G0[celli] += w*(nutw[facei] + nuw[facei])*magGradUw[facei]*Cmu25*sqrt(k[celli])/(kappa*y[facei]);
        }
    }
}


void Foam::cpuOmegaWallFunctionExecutor::computeUpdateCoeffs
(
    const deviceField<label>& faceCells,
    const deviceField<scalar>& G0,
    const deviceField<scalar>& omega0,
          deviceField<scalar>& G,
          deviceField<scalar>& omega
) const
{
    // forAll(*this, facei)
    for(label facei=0; facei<faceCells.size(); ++facei)
    {
        const label celli = faceCells[facei];

        G[celli] = G0[celli];
        omega[celli] = omega0[celli];
    }
}


void Foam::cpuOmegaWallFunctionExecutor::computeWeigthedUpdateCoeffs
(
    const scalar               tol,
    const deviceField<label>&  faceCells,
    const deviceField<scalar>& G0,
    const deviceField<scalar>& omega0,
    const deviceField<scalar>& weights,
          deviceField<scalar>& G,
          deviceField<scalar>& omega,
          deviceField<scalar>& omegaf
) const
{
    //forAll(weights, facei)
    for(label facei=0; facei<weights.size(); ++facei)
    {
        const scalar w = weights[facei];

        if (w > tol)
        {
            const label celli = faceCells[facei];

            G[celli] = (1.0 - w)*G[celli] + w*G0[celli];
            omega[celli] = (1.0 - w)*omega[celli] + w*omega0[celli];
            omegaf[facei] = omega[celli];
        }
    }
}


// * * * * * * * * * * * * * Explicit instantiations  * * * * * * * * * * * //

// ************************************************************************* //


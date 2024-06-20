/*---------------------------------------------------------------------------*-------------------------------------------------------------------------------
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

#include "cpuNutUSpaldingWallFunctionExecutor.H"
// #include "deviceNutUSpaldingWallFunction.H"

// * * * * * * * * * * * * Public Member Functions * * * * * * * * * * * * * //

void Foam::cpuNutUSpaldingWallFunctionExecutor::calcNut
(
    const deviceField<scalar>& UTau,
    const deviceField<scalar>& magGradU,
    const deviceField<scalar>& nuw,
    deviceField<scalar>& nutw
) const
{
    for (label facei = 0; facei < nutw.size(); ++facei)
    {
        nutw[facei] = max
        (
            scalar(0),
            sqr(UTau[facei])/(magGradU[facei] + ROOTVSMALL) - nuw[facei]
        );
    }
    return;
}

void Foam::cpuNutUSpaldingWallFunctionExecutor::calcNutTol
(
    const scalar tolerance,
    const deviceField<scalar>& err,
    const deviceField<scalar>& patchField,
    deviceField<scalar>& nutw
) const
{
    for (label facei = 0; facei < nutw.size(); ++facei)
    {
        if (err[facei] < tolerance)
        {
            nutw[facei] = patchField[facei];
        }
    }
    return;
}

void Foam::cpuNutUSpaldingWallFunctionExecutor::calcUTau
(
    const scalar tolerance,
    const scalar maxIter,
    const scalar kappa,
    const scalar E,
    const deviceField<scalar>& nutw,
    const deviceField<scalar>& nuw,
    const deviceField<scalar>& magGradU,
    const deviceField<scalar>& magUp,
    const deviceField<scalar>& y,
    deviceField<scalar>& err,
    deviceField<scalar>& uTau
) const
{

    for (label facei = 0; facei < uTau.size(); ++facei)
    {
        scalar ut = sqrt((nutw[facei] + nuw[facei])*magGradU[facei]);
        // Note: for exact restart seed with laminar viscosity only:
        //scalar ut = sqrt(nuw[facei]*magGradU[facei]);

        if (ROOTVSMALL < ut)
        {
            int iter = 0;

            do
            {
                const scalar kUu = min(kappa*magUp[facei]/ut, scalar(50));
                const scalar fkUu = exp(kUu) - 1 - kUu*(1 + 0.5*kUu);

                const scalar f =
                    - ut*y[facei]/nuw[facei]
                    + magUp[facei]/ut
                    + 1.0/E*(fkUu - 1.0/6.0*kUu*sqr(kUu));

                const scalar df =
                    y[facei]/nuw[facei]
                  + magUp[facei]/sqr(ut)
                  + 1.0/E*kUu*fkUu/ut;

                const scalar uTauNew = ut + f/df;
                err[facei] = mag((ut - uTauNew)/ut);
                ut = uTauNew;

                //iterations_++;

            } while
            (
                ut > ROOTVSMALL
             && err[facei] > tolerance
             && ++iter < maxIter
            );

            uTau[facei] = max(scalar(0), ut);

            //invocations_++;
            //if (iter > 1)
            //{
            //    nontrivial_++;
            //}
            //if (iter >= maxIter_)
            //{
            //    nonconvergence_++;
            //}
        }
    }
    return;
}

// Sample executor
/* void Foam::cpuNutUSpaldingWallFunctionExecutor::FunctionName
(
    const deviceNutUSpaldingWallFunction& me,
    otherArgsType& otherArguments
) const
{

    return;
} */

// * * * * * * * * * * * * * Explicit instantiations  * * * * * * * * * * * //

// ************************************************************************* //


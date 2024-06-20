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

#include "cudaNutUSpaldingWallFunctionExecutor.H"
// #include "deviceNutUSpaldingWallFunction.H"
#include "cudaError.H"

// * * * * * * * * * * * * * * * * CUDA Kernels  * * * * * * * * * * * * * * //

__global__
void cudaCalcNut
(
    const int size,
    const double rootvsmall,
    const double * const UTau,
    const double * const magGradU,
    const double * const nuw,
    double * const nutw
)
{
    const int idx = blockIdx.x * blockDim.x + threadIdx.x;
    const int stride = gridDim.x * blockDim.x;
    for (int facei = idx; facei < size; facei += stride)
    {
        nutw[facei] = max
        (
            0.0,
            pow(UTau[facei], 2)/(magGradU[facei] + rootvsmall) - nuw[facei]
        );
    }
    return;
}

__global__
void cudaCalcNutTol
(
    const int size,
    const double tolerance,
    const double * const err,
    const double * const patchField,
    double * const nutw
)
{
    const int idx = blockIdx.x * blockDim.x + threadIdx.x;
    const int stride = gridDim.x * blockDim.x;
    for (int facei = idx; facei < size; facei += stride)
    {
        if (err[facei] < tolerance)
        {
            nutw[facei] = patchField[facei];
        }
    }
    return;
}

__global__
void cudaCalcUTau
(
    const int size,
    const double rootvsmall,
    const double tolerance,
    const double maxIter,
    const double kappa,
    const double E,
    const double * const nutw,
    const double * const nuw,
    const double * const magGradU,
    const double * const magUp,
    const double * const y,
    double * const err,
    double * const uTau
)
{
    const int idx = blockIdx.x * blockDim.x + threadIdx.x;
    const int stride = gridDim.x * blockDim.x;
    for (int facei = idx; facei < size; facei += stride)
    {
        double ut = sqrt((nutw[facei] + nuw[facei])*magGradU[facei]);
        // Note: for exact restart seed with laminar viscosity only:
        //scalar ut = sqrt(nuw[facei]*magGradU[facei]);

        if (rootvsmall < ut)
        {
            int iter = 0;

            do
            {
                const double kUu = min(kappa*magUp[facei]/ut, 50.0);
                const double fkUu = exp(kUu) - 1 - kUu*(1 + 0.5*kUu);

                const double f =
                    - ut*y[facei]/nuw[facei]
                    + magUp[facei]/ut
                    + 1.0/E*(fkUu - 1.0/6.0*kUu*pow(kUu, 2));

                const double df =
                    y[facei]/nuw[facei]
                  + magUp[facei]/pow(ut, 2)
                  + 1.0/E*kUu*fkUu/ut;

                const double uTauNew = ut + f/df;
                err[facei] = fabs((ut - uTauNew)/ut);
                ut = uTauNew;

                //iterations_++;

            } while
            (
                ut > rootvsmall
             && err[facei] > tolerance
             && ++iter < maxIter
            );

            uTau[facei] = max(0.0, ut);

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

// * * * * * * * * * * * * Public Member Functions * * * * * * * * * * * * * //

void Foam::cudaNutUSpaldingWallFunctionExecutor::calcNut
(
    const deviceField<scalar>& UTau,
    const deviceField<scalar>& magGradU,
    const deviceField<scalar>& nuw,
    deviceField<scalar>& nutw
) const
{
    const label size = nutw.size();
    if (size)
    {
        const int numBlocks = SET_NUM_BLOCKS(size);
        cudaCalcNut<<<numBlocks, NUM_THREADS_PER_BLOCK>>>
        (
            size,
            ROOTVSMALL,
            UTau.cdata(),
            magGradU.cdata(),
            nuw.cdata(),
            nutw.data()
        );
        CHECK_LAST_CUDA_ERROR();
    }
    return;
}


void Foam::cudaNutUSpaldingWallFunctionExecutor::calcNutTol
(
    const scalar tolerance,
    const deviceField<scalar>& err,
    const deviceField<scalar>& patchField,
    deviceField<scalar>& nutw
) const
{
    const label size = nutw.size();
    if (size)
    {
        const int numBlocks = SET_NUM_BLOCKS(size);
        cudaCalcNutTol<<<numBlocks, NUM_THREADS_PER_BLOCK>>>
        (
            size,
            tolerance,
            err.cdata(),
            patchField.cdata(),
            nutw.data()
        );
        CHECK_LAST_CUDA_ERROR();
    }
    return;
}

void Foam::cudaNutUSpaldingWallFunctionExecutor::calcUTau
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
    const label size = nutw.size();
    if (size)
    {
        const int numBlocks = SET_NUM_BLOCKS(size);
        cudaCalcUTau<<<numBlocks, NUM_THREADS_PER_BLOCK>>>
        (
            size,
            ROOTVSMALL,
            tolerance,
            maxIter,
            kappa,
            E,
            nutw.cdata(),
            nuw.cdata(),
            magGradU.cdata(),
            magUp.cdata(),
            y.cdata(),
            err.data(),
            uTau.data()
        );
        CHECK_LAST_CUDA_ERROR();
    }
    return;
}

// * * * * * * * * * * * * * Explicit instantiations  * * * * * * * * * * * //

// ************************************************************************* //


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

#include "cudaError.H"
#include "cudaOmegaWallFunctionExecutor.H"

// * * * * * * * * * * * * * * * * CUDA Kernels  * * * * * * * * * * * * * * //

__global__
void cudaweightsComputation
(
    const int size,
    const int * const faceCells,
    double * weights
)
{
    const int idx = blockIdx.x * blockDim.x + threadIdx.x;
    const int stride = gridDim.x * blockDim.x;

    for (int facei = idx; facei < size; facei += stride)
    {
        atomicAdd(&weights[faceCells[facei]], 1);
    }
    return;
}

__global__
void cudaZeroGradCond
(
    const int size,
    const int * const faceCells,
    const double * const omega,
    double * omegaPatch
)
{
    const int idx = blockIdx.x * blockDim.x + threadIdx.x;
    const int stride = gridDim.x * blockDim.x;
    
    for(int facei = idx; facei < size; facei += stride)
    {
        omegaPatch[facei] = omega[faceCells[facei]];
    }
    return;
}

__global__
void cudaCalcOmegaStepWise
(
    const int size,
    const double Cmu25,
    const double beta1,
    const double kappa,
    const double yPlusLam,
    const int * const faceCells,
    const double * const k,
    const double * const nuw,
    const double * const cornerWeights,
    const double * const y,
    double * omega0
)
{
    const int idx = blockIdx.x * blockDim.x + threadIdx.x;
    const int stride = gridDim.x * blockDim.x;
    
    for(int facei = idx; facei < size; facei += stride)
    {
        const int celli = faceCells[facei];
        const double yPlus = Cmu25*y[facei]*sqrt(k[celli])/nuw[facei];
        const double w = cornerWeights[facei];

        // Contribution from the viscous sublayer
        const double omegaVis = 6.0*nuw[facei]/(beta1*y[facei]*y[facei]);

        // Contribution from the inertial sublayer
        const double omegaLog = sqrt(k[celli])/(Cmu25*kappa*y[facei]);

        if (yPlus > yPlusLam)
        {
            atomicAdd(&omega0[celli], w*omegaLog);
        }
        else
        {
            atomicAdd(&omega0[celli], w*omegaVis);
        }
    }
    return;
}

__global__
void cudaCalcOmegaBinomial
(
    const int size,
    const double Cmu25,
    const double beta1,
    const double kappa,
    const double yPlusLam,
    const double n,
    const int * const faceCells,
    const double * const k,
    const double * const nuw,
    const double * const cornerWeights,
    const double * const y,
    double * omega0
)
{
    const int idx = blockIdx.x * blockDim.x + threadIdx.x;
    const int stride = gridDim.x * blockDim.x;
    
    for(int facei = idx; facei < size; facei += stride)
    {
        const int celli = faceCells[facei];
        const double yPlus = Cmu25*y[facei]*sqrt(k[celli])/nuw[facei];
        const double w = cornerWeights[facei];

        // Contribution from the viscous sublayer
        const double omegaVis = 6.0*nuw[facei]/(beta1*y[facei]*y[facei]);

        // Contribution from the inertial sublayer
        const double omegaLog = sqrt(k[celli])/(Cmu25*kappa*y[facei]);

        atomicAdd(&omega0[celli], w*pow(pow(omegaVis, n) + pow(omegaLog, n), double(1)/n));
    }
    return;
}

__global__
void cudaCalcOmegaMax
(
    const int size,
    const double Cmu25,
    const double beta1,
    const double kappa,
    const double yPlusLam,
    const int * const faceCells,
    const double * const k,
    const double * const nuw,
    const double * const cornerWeights,
    const double * const y,
    double * omega0
)
{
    const int idx = blockIdx.x * blockDim.x + threadIdx.x;
    const int stride = gridDim.x * blockDim.x;
    
    for(int facei = idx; facei < size; facei += stride)
    {
        const int celli = faceCells[facei];
        const double yPlus = Cmu25*y[facei]*sqrt(k[celli])/nuw[facei];
        const double w = cornerWeights[facei];

        // Contribution from the viscous sublayer
        const double omegaVis = 6.0*nuw[facei]/(beta1*y[facei]*y[facei]);

        // Contribution from the inertial sublayer
        const double omegaLog = sqrt(k[celli])/(Cmu25*kappa*y[facei]);

        // (PH:Eq. 27)
        atomicAdd(&omega0[celli], max(omegaVis, omegaLog));
    }
    return;
}

__global__
void cudaCalcOmegaExp
(
    const int size,
    const double Cmu25,
    const double beta1,
    const double kappa,
    const double yPlusLam,
    const int * const faceCells,
    const double * const k,
    const double * const nuw,
    const double * const cornerWeights,
    const double * const y,
    double * omega0
)
{
    const int idx = blockIdx.x * blockDim.x + threadIdx.x;
    const int stride = gridDim.x * blockDim.x;
    
    for(int facei = idx; facei < size; facei += stride)
    {
        const int celli = faceCells[facei];
        const double yPlus = Cmu25*y[facei]*sqrt(k[celli])/nuw[facei];
        const double w = cornerWeights[facei];

        // Contribution from the viscous sublayer
        const double omegaVis = 6.0*nuw[facei]/(beta1*y[facei]*y[facei]);

        // Contribution from the inertial sublayer
        const double omegaLog = sqrt(k[celli])/(Cmu25*kappa*y[facei]);

        // (PH:Eq. 31)
        const double yPlusSqr = yPlus*yPlus;
        const double yPlusP4 = yPlusSqr*yPlusSqr;
        const double Gamma = 0.01*yPlusP4/(1 + 5*yPlus);
        const double invGamma = double(1)/(Gamma + Foam::ROOTVSMALL);

        atomicAdd(&omega0[celli], w*(omegaVis*exp(-Gamma) + omegaLog*exp(-invGamma)));
    }
    return;
}

__global__
void cudaCalcOmegaTanh
(
    const int size,
    const double Cmu25,
    const double beta1,
    const double kappa,
    const double yPlusLam,
    const int * const faceCells,
    const double * const k,
    const double * const nuw,
    const double * const cornerWeights,
    const double * const y,
    double * omega0
)
{
    const int idx = blockIdx.x * blockDim.x + threadIdx.x;
    const int stride = gridDim.x * blockDim.x;
    
    for(int facei = idx; facei < size; facei += stride)
    {
        const int celli = faceCells[facei];
        const double yPlus = Cmu25*y[facei]*sqrt(k[celli])/nuw[facei];
        const double w = cornerWeights[facei];

        // Contribution from the viscous sublayer
        const double omegaVis = 6.0*nuw[facei]/(beta1*y[facei]*y[facei]);

        // Contribution from the inertial sublayer
        const double omegaLog = sqrt(k[celli])/(Cmu25*kappa*y[facei]);

        // (KAS:Eqs. 33-34)
        const double yPlusSqr = (0.1*yPlus)*(0.1*yPlus);
        const double yPlusP4 = yPlusSqr*yPlusSqr;
        const double phiTanh = tanh(yPlusP4);
        const double b1 = omegaVis + omegaLog;
        const double b2 = pow(pow(omegaVis, 1.2) + pow(omegaLog, 1.2), 1.0/1.2);

        atomicAdd(&omega0[celli], phiTanh*b1 + (1 - phiTanh)*b2);
    }
    return;
}

__global__
void cudaCalcG
(
    const bool blenderNotStepWise,
    const int size,
    const double Cmu25,
    const double beta1,
    const double kappa,
    const double yPlusLam,
    const int * const faceCells,
    const double * const k,
    const double * const nuw,
    const double * const nutw,
    const double * const cornerWeights,
    const double * const y,
    const double * const magGradUw,
    double * G0
)
{
    const int idx = blockIdx.x * blockDim.x + threadIdx.x;
    const int stride = gridDim.x * blockDim.x;
    
    for(int facei = idx; facei < size; facei += stride)
    {
        const int celli = faceCells[facei];
        const double yPlus = Cmu25*y[facei]*sqrt(k[celli])/nuw[facei];
        const double w = cornerWeights[facei];

        // Contribution from the viscous sublayer
        const double omegaVis = 6.0*nuw[facei]/(beta1*y[facei]*y[facei]);

        // Contribution from the inertial sublayer
        const double omegaLog = sqrt(k[celli])/(Cmu25*kappa*y[facei]);

        if(blenderNotStepWise || yPlus > yPlusLam)
        {
            atomicAdd
            (
                &G0[celli],
                w*(nutw[facei] + nuw[facei])*magGradUw[facei]*Cmu25*
                sqrt(k[celli])/(kappa*y[facei])
            );
        }
    }
    return;
}

__global__
void cudaUpdataCoeffs
(
    const int size,
    const int * const faceCells,
    const double * const G0,
    const double * const omega0,
    double * G,
    double * omega
)
{
    const int idx = blockIdx.x * blockDim.x + threadIdx.x;
    const int stride = gridDim.x * blockDim.x;
    
    for(int facei = idx; facei < size; facei += stride)
    {
        const int celli = faceCells[facei];

        G[celli] = G0[celli];
        omega[celli] = omega0[celli];
    }
    return;
}

__global__
void cudaWeightedUpdataCoeffs
(
    const int size,
    const double tol,
    const int * const faceCells,
    const double * const G0,
    const double * const omega0,
    const double * const weights,
    double * G,
    double * omega,
    double * omegaf
)
{
    const int idx = blockIdx.x * blockDim.x + threadIdx.x;
    const int stride = gridDim.x * blockDim.x;
    
    for(int facei = idx; facei < size; facei += stride)
    {
        const double w = weights[facei];

        if (w > tol)
        {
            const int celli = faceCells[facei];

            G[celli] = (1.0 - w)*G[celli] + w*G0[celli];
            omega[celli] = (1.0 - w)*omega[celli] + w*omega0[celli];
            omegaf[facei] = omega[celli];
        }
    }
    return;
}

// * * * * * * * * * * * * Public Member Functions * * * * * * * * * * * * * //

void Foam::cudaOmegaWallFunctionExecutor::weightsComputation
(
    const deviceField<label>&  faceCells,
          deviceField<scalar>& weights
) const
{    
    const label size = faceCells.size();

    if(size)
    {
        const int numBlocks = SET_NUM_BLOCKS(size);
        cudaweightsComputation<<<numBlocks, NUM_THREADS_PER_BLOCK>>>
        (
            size,
            faceCells.cdata(),
            weights.data()
        );
        CHECK_LAST_CUDA_ERROR();
    }
    return;
}


void Foam::cudaOmegaWallFunctionExecutor::applyZeroGradientCond
(
    const deviceField<label>& faceCells,
    const deviceField<scalar>& omega,
          devicePatchField<scalar>& omegaPatch
) const
{
    const label size = faceCells.size();

    if(size)
    {
        const int numBlocks = SET_NUM_BLOCKS(size);
        cudaZeroGradCond<<<numBlocks, NUM_THREADS_PER_BLOCK>>>
        (
            size,
            faceCells.cdata(),
            omega.cdata(),
            omegaPatch.data()
        );
        CHECK_LAST_CUDA_ERROR();
    }
    return;
}


void Foam::cudaOmegaWallFunctionExecutor::calculateOmegaStepWise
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
    const label size = faceCells.size();

    if(size)
    {
        const int numBlocks = SET_NUM_BLOCKS(size);
        cudaCalcOmegaStepWise<<<numBlocks, NUM_THREADS_PER_BLOCK>>>
        (
            size,
            Cmu25,
            beta1,
            kappa,
            yPlusLam,
            faceCells.cdata(),
            k.cdata(),
            nuw.cdata(),
            cornerWeights.cdata(),
            y.cdata(),
            omega0.data()
        );
        CHECK_LAST_CUDA_ERROR();
    }
    return;
}


void Foam::cudaOmegaWallFunctionExecutor::calculateOmegaBinomial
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
    const label size = faceCells.size();

    if(size)
    {
        const int numBlocks = SET_NUM_BLOCKS(size);
        cudaCalcOmegaBinomial<<<numBlocks, NUM_THREADS_PER_BLOCK>>>
        (
            size,
            Cmu25,
            beta1,
            kappa,
            yPlusLam,
            n,
            faceCells.cdata(),
            k.cdata(),
            nuw.cdata(),
            cornerWeights.cdata(),
            y.cdata(),
            omega0.data()
        );
        CHECK_LAST_CUDA_ERROR();
    }
    return;
}


void Foam::cudaOmegaWallFunctionExecutor::calculateOmegaMax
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
    const label size = faceCells.size();

    if(size)
    {
        const int numBlocks = SET_NUM_BLOCKS(size);
        cudaCalcOmegaMax<<<numBlocks, NUM_THREADS_PER_BLOCK>>>
        (
            size,
            Cmu25,
            beta1,
            kappa,
            yPlusLam,
            faceCells.cdata(),
            k.cdata(),
            nuw.cdata(),
            cornerWeights.cdata(),
            y.cdata(),
            omega0.data()
        );
        CHECK_LAST_CUDA_ERROR();
    }
    return;
}


void Foam::cudaOmegaWallFunctionExecutor::calculateOmegaExponential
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
    const label size = faceCells.size();

    if(size)
    {
        const int numBlocks = SET_NUM_BLOCKS(size);
        cudaCalcOmegaExp<<<numBlocks, NUM_THREADS_PER_BLOCK>>>
        (
            size,
            Cmu25,
            beta1,
            kappa,
            yPlusLam,
            faceCells.cdata(),
            k.cdata(),
            nuw.cdata(),
            cornerWeights.cdata(),
            y.cdata(),
            omega0.data()
        );
        CHECK_LAST_CUDA_ERROR();
    }
    return;
}


void Foam::cudaOmegaWallFunctionExecutor::calculateOmegaTanh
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
    const label size = faceCells.size();

    if(size)
    {
        const int numBlocks = SET_NUM_BLOCKS(size);
        cudaCalcOmegaTanh<<<numBlocks, NUM_THREADS_PER_BLOCK>>>
        (
            size,
            Cmu25,
            beta1,
            kappa,
            yPlusLam,
            faceCells.cdata(),
            k.cdata(),
            nuw.cdata(),
            cornerWeights.cdata(),
            y.cdata(),
            omega0.data()
        );
        CHECK_LAST_CUDA_ERROR();
    }
    return;
}


void Foam::cudaOmegaWallFunctionExecutor::calculateG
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
    const label size = faceCells.size();

    if(size)
    {
        const int numBlocks = SET_NUM_BLOCKS(size);
        cudaCalcG<<<numBlocks, NUM_THREADS_PER_BLOCK>>>
        (
            blenderNotStepWise,
            size,
            Cmu25,
            beta1,
            kappa,
            yPlusLam,
            faceCells.cdata(),
            k.cdata(),
            nuw.cdata(),
            nutw.cdata(),
            cornerWeights.cdata(),
            y.cdata(),
            magGradUw.cdata(),
            G0.data()
        );
        CHECK_LAST_CUDA_ERROR();
    }
    return;
}


void Foam::cudaOmegaWallFunctionExecutor::computeUpdateCoeffs
(
    const deviceField<label>& faceCells,
    const deviceField<scalar>& G0,
    const deviceField<scalar>& omega0,
          deviceField<scalar>& G,
          deviceField<scalar>& omega
) const
{
    const label size = faceCells.size();

    if(size)
    {
        const int numBlocks = SET_NUM_BLOCKS(size);
        cudaUpdataCoeffs<<<numBlocks, NUM_THREADS_PER_BLOCK>>>
        (
            size,
            faceCells.cdata(),
            G0.cdata(),
            omega0.cdata(),
            G.data(),
            omega.data()
        );
        CHECK_LAST_CUDA_ERROR();
    }
    return;
}


void Foam::cudaOmegaWallFunctionExecutor::computeWeigthedUpdateCoeffs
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
    const label size = faceCells.size();

    if(size)
    {
        const int numBlocks = SET_NUM_BLOCKS(size);
        cudaWeightedUpdataCoeffs<<<numBlocks, NUM_THREADS_PER_BLOCK>>>
        (
            size,
            tol,
            faceCells.cdata(),
            G0.cdata(),
            omega0.cdata(),
            weights.cdata(),
            G.data(),
            omega.data(),
            omegaf.data()
        );
        CHECK_LAST_CUDA_ERROR();
    }
    return;
}


// * * * * * * * * * * * * * Explicit instantiations  * * * * * * * * * * * //

// ************************************************************************* //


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

#include "cudakOmegaSSTDESExecutor.H"
#include "cudaError.H"

// * * * * * * * * * * * * * * * * CUDA Kernels  * * * * * * * * * * * * * * //

__global__
void cudacorrectNutExecutor
(
    const int size,
    const double * const gradU, // tensor
    double * const S2
)
{
    const int idx = blockIdx.x * blockDim.x + threadIdx.x;
    const int stride = gridDim.x * blockDim.x;
    for(int celli = idx; celli < size; celli += stride)
    {

        S2[celli] = 2*gradU[9*celli]*gradU[9*celli]
                  + 2*gradU[9*celli+4]*gradU[9*celli+4]
                  + 2*gradU[9*celli+8]*gradU[9*celli+8]
                  + (gradU[9*celli+1]+gradU[9*celli+3])*(gradU[9*celli+1]+gradU[9*celli+3])
                  + (gradU[9*celli+2]+gradU[9*celli+6])*(gradU[9*celli+2]+gradU[9*celli+6])
                  + (gradU[9*celli+5]+gradU[9*celli+7])*(gradU[9*celli+5]+gradU[9*celli+7]);
        // S2 = 2*magSqr(symm(gradU))
    }

    return;
}

__global__
void cudarExecutor
(
    const int size,
    const double small,
    const double kappa,
    const double * const nur,
    const double * const magGradU,
    const double * const y,
    double * const tr
)
{
    const int idx = blockIdx.x * blockDim.x + threadIdx.x;
    const int stride = gridDim.x * blockDim.x;
    for(int celli = idx; celli < size; celli += stride)
    {
        tr[celli] = min(nur[celli]/(max(magGradU[celli], small)*(kappa*kappa*y[celli]*y[celli])), 10.0);
    }

    return;
}

__global__
void cudaComputeCDkOmegaExecutor
(
    const int size,
    const double alphaOmega2,
    const double * const gradk,
    const double * const gradOmega,
    const double * const omega,
    double * const CDkOmega
)
{
    const int idx = blockIdx.x * blockDim.x + threadIdx.x;
    const int stride = gridDim.x * blockDim.x;
    for(int celli = idx; celli < size; celli += stride)
    {
        CDkOmega[celli] = (2*alphaOmega2)*(
            gradk[3*celli+0]*gradOmega[3*celli+0] +
            gradk[3*celli+1]*gradOmega[3*celli+1] +
            gradk[3*celli+2]*gradOmega[3*celli+2]
        )/omega[celli];
    }

    return;
}

__global__
void cudaComputeS2Executor
(
    const int size,
    const double * const dTilda,
    const double * const lengthScaleRAS,
    const double * const Ssigma,
    double * const S2
)
{
    const int idx = blockIdx.x * blockDim.x + threadIdx.x;
    const int stride = gridDim.x * blockDim.x;
    for(int celli = idx; celli < size; celli += stride)
    {
        const double posdTildaMinusLSRAS =
                    ((dTilda[celli] - lengthScaleRAS[celli]) > 0) ? 1.0 : 0.0;
        S2[celli] = posdTildaMinusLSRAS*S2[celli]
                    + (1.0 - posdTildaMinusLSRAS)*(Ssigma[celli]*Ssigma[celli]);
    }

    return;
}

__global__
void cudaComputeNegdTMinusLSRASExecutor
(
    const int size,
    const double * const dTilda,
    const double * const lengthScaleRAS,
    double * const result
)
{
    const int idx = blockIdx.x * blockDim.x + threadIdx.x;
    const int stride = gridDim.x * blockDim.x;
    for(int celli = idx; celli < size; celli += stride)
    {
        result[celli] = ((dTilda[celli] - lengthScaleRAS[celli]) < 0) ? 1.0 : 0.0;
    }

    return;
}

// * * * * * * * * * * * * Public Member Functions * * * * * * * * * * * * * //

void Foam::cudakOmegaSSTDESExecutor::correctNutExecutor
(
    const deviceField<tensor>& gradU,
    deviceField<scalar>& S2
) const
{
    const label size = S2.size();
    if (size)
    {
        const int numBlocks = SET_NUM_BLOCKS(size);
        cudacorrectNutExecutor<<<numBlocks, NUM_THREADS_PER_BLOCK>>>
        (
            size,
            reinterpret_cast<const double*>(gradU.cdata()),
            S2.data()
        );
        CHECK_LAST_CUDA_ERROR();
    }
    return;
}

void Foam::cudakOmegaSSTDESExecutor::rExecutor
(
    const scalar kappa,
    const deviceField<scalar>& nur,
    const deviceField<scalar>& magGradU,
    const deviceField<scalar>& y,
    deviceField<scalar>& tr
) const
{
    const label size = tr.size();
    if (size)
    {
        const int numBlocks = SET_NUM_BLOCKS(size);
        cudarExecutor<<<numBlocks, NUM_THREADS_PER_BLOCK>>>
        (
            size,
            SMALL,
            kappa,
            nur.cdata(),
            magGradU.cdata(),
            y.cdata(),
            tr.data()
        );
        CHECK_LAST_CUDA_ERROR();
    }

    return;
}

void Foam::cudakOmegaSSTDESExecutor::computeCDkOmegaExecutor
(
    const scalar alphaOmega2,
    const deviceField<vector>& gradk,
    const deviceField<vector>& gradOmega,
    const deviceField<scalar>& omega,
    deviceField<scalar>& CDkOmega
) const
{
    const label size = CDkOmega.size();
    if (size)
    {
        const int numBlocks = SET_NUM_BLOCKS(size);
        cudaComputeCDkOmegaExecutor<<<numBlocks, NUM_THREADS_PER_BLOCK>>>
        (
            size,
            alphaOmega2,
            reinterpret_cast<const double*>(gradk.cdata()),
            reinterpret_cast<const double*>(gradOmega.cdata()),
            omega.cdata(),
            CDkOmega.data()
        );
        CHECK_LAST_CUDA_ERROR();
    }

    return;
}

void Foam::cudakOmegaSSTDESExecutor::computeS2Executor
(
    const deviceField<scalar>& dTilda,
    const deviceField<scalar>& lengthScaleRAS,
    const deviceField<scalar>& Ssigma,
    deviceField<scalar>& S2
) const
{
    const label size = S2.size();
    if (size)
    {
        const int numBlocks = SET_NUM_BLOCKS(size);
        cudaComputeS2Executor<<<numBlocks, NUM_THREADS_PER_BLOCK>>>
        (
            size,
            dTilda.cdata(),
            lengthScaleRAS.cdata(),
            Ssigma.cdata(),
            S2.data()
        );
        CHECK_LAST_CUDA_ERROR();
    }

    return;
}

void Foam::cudakOmegaSSTDESExecutor::computeNegdTMinusLSRASExecutor
(
    const deviceField<scalar>& dTilda,
    const deviceField<scalar>& lengthScaleRAS,
    deviceField<scalar>& result
) const
{
    const label size = result.size();
    if (size)
    {
        const int numBlocks = SET_NUM_BLOCKS(size);
        cudaComputeNegdTMinusLSRASExecutor<<<numBlocks, NUM_THREADS_PER_BLOCK>>>
        (
            size,
            dTilda.cdata(),
            lengthScaleRAS.cdata(),
            result.data()
        );
        CHECK_LAST_CUDA_ERROR();
    }

    return;
}

// * * * * * * * * * * * * * Explicit instantiations  * * * * * * * * * * * //

// ************************************************************************* //


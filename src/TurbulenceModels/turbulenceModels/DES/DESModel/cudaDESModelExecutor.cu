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

#include "cudaDESModelExecutor.H"
#include "mathematicalConstants.H"
#include "cudaError.H"

// * * * * * * * * * * * * * * * * CUDA Kernels  * * * * * * * * * * * * * * //

__global__
void cudaSsigmaExecutor
(
    const int size,
    const double eps0,
    const double max2,
    const double piBy3,
    const double coeff,
    const double * const maxTen2,
    const double * const minTen2,
    const double * const gradU,
    double * const result
)
{
    const int idx = blockIdx.x * blockDim.x + threadIdx.x;
    const int stride = gridDim.x * blockDim.x;
    for(int celli = idx; celli < size; celli += stride)
    {
        // G = max(min(gradUPtr[celli].T() & gradUPtr[celli], maxTen2), minTen2);
        double G[9];
        const double * const gU = &gradU[celli];
        G[0] = max(min(gU[0]*gU[0] + gU[3]*gU[3] + gU[6]*gU[6], maxTen2[0]), minTen2[0]);
        G[1] = max(min(gU[0]*gU[1] + gU[3]*gU[4] + gU[6]*gU[7], maxTen2[1]), minTen2[1]);
        G[2] = max(min(gU[0]*gU[2] + gU[3]*gU[5] + gU[6]*gU[8], maxTen2[2]), minTen2[2]);
        G[3] = max(min(gU[1]*gU[0] + gU[4]*gU[3] + gU[7]*gU[6], maxTen2[3]), minTen2[3]);
        G[4] = max(min(gU[1]*gU[1] + gU[4]*gU[4] + gU[7]*gU[7], maxTen2[4]), minTen2[4]);
        G[5] = max(min(gU[1]*gU[2] + gU[4]*gU[5] + gU[7]*gU[8], maxTen2[5]), minTen2[5]);
        G[6] = max(min(gU[2]*gU[0] + gU[5]*gU[3] + gU[8]*gU[6], maxTen2[6]), minTen2[6]);
        G[7] = max(min(gU[2]*gU[1] + gU[5]*gU[4] + gU[8]*gU[7], maxTen2[7]), minTen2[7]);
        G[8] = max(min(gU[2]*gU[2] + gU[5]*gU[5] + gU[8]*gU[8], maxTen2[8]), minTen2[8]);

        // Tensor invariants
        const double I1 = G[1] + G[5] + G[9]; // I1 = tr(G)
        const double trGG = G[1]*G[1] + G[5]*G[5] + G[9]*G[9] + 2.0*G[2]*G[4]
                            + 2.0*G[3]*G[7] + 2.0*G[6]*G[8]; // trGG = tr(G & G)
        const double I2 = 0.5*(pow(I1, 2.0) - trGG);
        const double I3 = G[1]*G[5]*G[9] + G[2]*G[6]*G[7] + G[3]*G[4]*G[8] - G[1]*G[6]*G[8]
                        - G[2]*G[4]*G[9] - G[3]*G[5]*G[7]; // I3 = det(G);

        const double alpha1 = max(pow(I1, 2.0)/9.0 - I2/3.0, eps0);
        const double alpha2 = pow(min(I1, max2), 3.0)/27.0 - I1*I2/6.0 + 0.5*I3;
        const double alpha3 = (1.0/3.0)*acos(max(-1.0 + eps0,
                                min(1.0 - eps0, alpha2/pow(alpha1, 3.0/2.0))));

        const double sigma1 = sqrt(max(I1/3.0 + 2.0*sqrt(alpha1)*cos(alpha3), eps0));
        const double sigma2 = sqrt(max(I1/3.0 - 2.0*sqrt(alpha1)*cos(piBy3 + alpha3), eps0));
        const double sigma3 = sqrt(max(I1/3.0 - 2.0*sqrt(alpha1)*cos(piBy3 - alpha3), eps0));

        result[celli] = coeff*sigma3*(sigma1 - sigma2)*(sigma2 - sigma3)
                            /max(pow(sigma1, 2.0), eps0);
    }

    return;
}


// * * * * * * * * * * * * Public Member Functions * * * * * * * * * * * * * //


void Foam::cudaDESModelExecutor::SsigmaExecutor
(
    const scalar coeff,
    const deviceField<tensor>& gradU,
    deviceField<scalar>& result
) const
{
    const label size = gradU.size();
    const tensor maxTen2 = tensor::max;
    const tensor minTen2 = tensor::min;
    if (size)
    {
        const int numBlocks = SET_NUM_BLOCKS(size);
        cudaSsigmaExecutor<<<numBlocks, NUM_THREADS_PER_BLOCK>>>
        (
            size,
            SMALL,
            GREAT,
            constant::mathematical::pi/3.0,
            coeff,
            reinterpret_cast<const double*>(&maxTen2),
            reinterpret_cast<const double*>(&minTen2),
            reinterpret_cast<const double*>(gradU.cdata()),
            result.data()
        );
        CHECK_LAST_CUDA_ERROR();
    }

    return;
}

// * * * * * * * * * * * * * Explicit instantiations  * * * * * * * * * * * //

// ************************************************************************* //


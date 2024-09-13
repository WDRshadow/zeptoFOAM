/*---------------------------------------------------------------------------*\
-------------------------------------------------------------------------------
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

#include "cudaLinearUpwindExecutor.H"
#include "cudaError.H"

// * * * * * * * * * * * * * * * * CUDA Kernels  * * * * * * * * * * * * * * //

__global__
void cudaComputeSfCorrInternal
(
    const int nFaces,
    const int* owner,
    const int* neighbour,
    const double* C,
    const double* Cf,
    const double* faceFlux,
    const double* gradVf,
    double* sfCorr
)
{
    const int idx = blockIdx.x * blockDim.x + threadIdx.x;
    const int stride = gridDim.x * blockDim.x;
    for(int facei=idx; facei<nFaces; facei += stride)
    {
        const int celli =
            (faceFlux[facei] > 0) ? owner[facei] : neighbour[facei];

        const double d[3] = {Cf[3*facei+0] - C[3*celli+0],
                             Cf[3*facei+1] - C[3*celli+1],
                             Cf[3*facei+2] - C[3*celli+2]};

        sfCorr[3*facei] = d[0] * gradVf[9*celli + 0] +
                          d[1] * gradVf[9*celli + 3] +
                          d[2] * gradVf[9*celli + 6];

        sfCorr[3*facei+1] = d[0] * gradVf[9*celli + 1] +
                            d[1] * gradVf[9*celli + 4] +
                            d[2] * gradVf[9*celli + 7];

        sfCorr[3*facei+2] = d[0] * gradVf[9*celli + 2] +
                            d[1] * gradVf[9*celli + 5] +
                            d[2] * gradVf[9*celli + 8];
    }
}

__global__
void cudaComputeSfCorrBoundary
(
    const int beginFace,
    const int nFaces,
    const int* owner,
    const double* iC,
    const double* pCf,
    const double* pd,
    const double* pfaceFlux,
    const double* igradVf,
    const double* pgradVf,
    const double* pgradVfNei,
          double* psfCorr
)
{
    const int idx = blockIdx.x * blockDim.x + threadIdx.x;
    const int stride = gridDim.x * blockDim.x;
    for(int facei=idx; facei<nFaces; facei += stride)
    {
        const int own = owner[beginFace + facei];

        if (pfaceFlux[facei] > 0)
        {
            // psfCorr[facei] = (pCf[facei] - iC[own]) & igradVf[own];

            const double d[3] = {pCf[3*facei+0] - iC[3*own+0],
                                 pCf[3*facei+1] - iC[3*own+1],
                                 pCf[3*facei+2] - iC[3*own+2]};

            psfCorr[3*facei] = d[0] * igradVf[9*own + 0] +
                               d[1] * igradVf[9*own + 3] +
                               d[2] * igradVf[9*own + 6];

            psfCorr[3*facei+1] = d[0] * igradVf[9*own + 1] +
                                 d[1] * igradVf[9*own + 4] +
                                 d[2] * igradVf[9*own + 7];

            psfCorr[3*facei+2] = d[0] * igradVf[9*own + 2] +
                                 d[1] * igradVf[9*own + 5] +
                                 d[2] * igradVf[9*own + 8];
        }
        else
        {
            // psfCorr[facei] =
            //    (pCf[facei] - pd[facei] - iC[own]) & pgradVfNei[facei];
            const double d[3] = {pCf[3*facei+0] - pd[3*facei+0] - iC[3*own+0],
                                 pCf[3*facei+1] - pd[3*facei+1] - iC[3*own+1],
                                 pCf[3*facei+2] - pd[3*facei+2] - iC[3*own+2]};

            psfCorr[3*facei] = d[0] * pgradVfNei[9*facei + 0] +
                               d[1] * pgradVfNei[9*facei + 3] +
                               d[2] * pgradVfNei[9*facei + 6];

            psfCorr[3*facei+1] = d[0] * pgradVfNei[9*facei + 1] +
                                 d[1] * pgradVfNei[9*facei + 4] +
                                 d[2] * pgradVfNei[9*facei + 7];

            psfCorr[3*facei+2] = d[0] * pgradVfNei[9*facei + 2] +
                                 d[1] * pgradVfNei[9*facei + 5] +
                                 d[2] * pgradVfNei[9*facei + 8];
        }
    }
}

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

namespace Foam
{

// * * * * * * * * * * * * Public Member Functions * * * * * * * * * * * * * //

void cudaLinearUpwindExecutor::computeSfCorrInternal
(
    const deviceField<label>& owner,
    const deviceField<label>& neighbour,
    const deviceField<vector>& C,
    const deviceField<vector>& Cf,
    const deviceField<scalar>& faceFlux,
    const deviceField<tensor>& gradVf,
    deviceField<vector>& sfCorr
) const
{
    if (faceFlux.size())
    {
        const int numBlocks = SET_NUM_BLOCKS(faceFlux.size());
        cudaComputeSfCorrInternal<<<numBlocks, NUM_THREADS_PER_BLOCK>>>
        (
            faceFlux.size(),
            owner.cdata(),
            neighbour.cdata(),
            reinterpret_cast<const double *>(C.cdata()),
            reinterpret_cast<const double *>(Cf.cdata()),
            faceFlux.cdata(),
            reinterpret_cast<const double *>(gradVf.cdata()),
            reinterpret_cast<double *>(sfCorr.data())
        );
        CHECK_LAST_CUDA_ERROR();
    }
}

void cudaLinearUpwindExecutor::computeSfCorrBoundary
(
    const label beginFace,
    const deviceField<label>& owner,
    const deviceField<vector>& iC,
    const deviceField<vector>& pCf,
    const deviceField<vector>& pd,
    const deviceField<scalar>& pfaceFlux,
    const deviceField<tensor>& igradVf,
    const deviceField<tensor>& pgradVf,
    const deviceField<tensor>& pgradVfNei,
    deviceField<vector>& psfCorr
) const
{
    if (pfaceFlux.size())
    {
        const int numBlocks = SET_NUM_BLOCKS(pfaceFlux.size());
        cudaComputeSfCorrBoundary<<<numBlocks, NUM_THREADS_PER_BLOCK>>>
        (
            beginFace,
            pfaceFlux.size(),
            owner.cdata(),
            reinterpret_cast<const double *>(iC.cdata()),
            reinterpret_cast<const double *>(pCf.cdata()),
            reinterpret_cast<const double *>(pd.cdata()),
            pfaceFlux.cdata(),
            reinterpret_cast<const double *>(igradVf.cdata()),
            reinterpret_cast<const double *>(pgradVf.cdata()),
            reinterpret_cast<const double *>(pgradVfNei.cdata()),
            reinterpret_cast<double *>(psfCorr.data())
        );
        CHECK_LAST_CUDA_ERROR();
    }
}

// * * * * * * * * * * * * * Explicit instantiations  * * * * * * * * * * * //

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

} // End namespace Foam

// ************************************************************************* //


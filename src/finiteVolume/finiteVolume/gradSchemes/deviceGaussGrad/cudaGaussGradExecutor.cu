/*---------------------------------------------------------------------------*  =========                 |
  \      /  F ield         | OpenFOAM: The Open Source CFD Toolbox
   \    /   O peration     |
    \  /    A nd           | www.openfoam.com
     \/     M anipulation  |
-------------------------------------------------------------------------------
    Copyright (C) 2011-2017 OpenFOAM Foundation
    Copyright (C) 2016-2022 OpenCFD Ltd.
    Copyright (C) 2022-2023 Cineca
-------------------------------------------------------------------------------
License
    This file is part of OpenFOAM.

    OpenFOAM is free software: you can redistribute it and/or modify it
    under the terms of the GNU General Public License as published by
    the Free Software Foundation, either version 3 of the License, or
    (at your option) any later version.

    OpenFOAM is distributed in the hope that it will be useful, but WITHOUT
    ANY WARRANTY; without even the implied warranty of MERCHANTABILITY or
    FITNESS FOR A PARTICULAR PURPOSE.  See the GNU General Public License
    for more details.

    You should have received a copy of the GNU General Public License
    along with OpenFOAM.  If not, see <http://www.gnu.org/licenses/>.

\*---------------------------------------------------------------------------*/

#include "cudaGaussGradExecutor.H"
#include "global.cuh"
#include "kernels.H"

// * * * * * * * * * * * * * * * * CUDA Kernels  * * * * * * * * * * * * * * //

template<int nComps>
__global__
void cudaComputeGaussGradInternal
(
    const int            nInternalFaces,
    const int *    const owner,
    const int *    const neighbour,
    const double * const Sf,
    const double * const sf,
          double * const gGrad
)
{
    int facei = blockIdx.x * blockDim.x + threadIdx.x;
    if (facei < nInternalFaces)
    {
        // Get the indices of the previous and the next cell
        int own = owner[facei];
        int nei = neighbour[facei];

        double Sfssf[3*nComps];
        for(int cmpt=0; cmpt < nComps; ++cmpt)
        {
            Sfssf[nComps*0 + cmpt] = sf[cmpt + facei*nComps] * Sf[facei*3];
            Sfssf[nComps*1 + cmpt] = sf[cmpt + facei*nComps] * Sf[facei*3 + 1];
            Sfssf[nComps*2 + cmpt] = sf[cmpt + facei*nComps] * Sf[facei*3 + 2];
        }

        for(int cmpt=0; cmpt < nComps; ++cmpt)
        {
            atomicAdd(&gGrad[3*cmpt +     3*nComps*own], Sfssf[3*cmpt + 0]);
            atomicAdd(&gGrad[3*cmpt + 1 + 3*nComps*own], Sfssf[3*cmpt + 1]);
            atomicAdd(&gGrad[3*cmpt + 2 + 3*nComps*own], Sfssf[3*cmpt + 2]);

            atomicAdd(&gGrad[3*cmpt +     3*nComps*nei], -Sfssf[3*cmpt + 0]);
            atomicAdd(&gGrad[3*cmpt + 1 + 3*nComps*nei], -Sfssf[3*cmpt + 1]);
            atomicAdd(&gGrad[3*cmpt + 2 + 3*nComps*nei], -Sfssf[3*cmpt + 2]);
        }
    }
}


template<int nComps>
__global__
void cudaComputeGaussGradBoundary
(
    const int            beginFace,
    const int            nPatchFaces,
    const int *    const owner,
    const double * const Sf,
    const double * const sf,
          double * const gGrad
)
{
    int facei = blockIdx.x * blockDim.x + threadIdx.x;
    if (facei < nPatchFaces)
    {
        // Extract indices
        int own = owner[facei + beginFace];

        double Sfssf[3*nComps];
        for(int cmpt=0; cmpt < nComps; ++cmpt)
        {
            Sfssf[nComps*0 + cmpt] = Sf[facei*3 + 0] * sf[cmpt + facei*nComps];
            Sfssf[nComps*1 + cmpt] = Sf[facei*3 + 1] * sf[cmpt + facei*nComps];
            Sfssf[nComps*2 + cmpt] = Sf[facei*3 + 2] * sf[cmpt + facei*nComps];
        }

        for(int cmpt=0; cmpt < nComps; ++cmpt)
        {
            atomicAdd(&gGrad[3*cmpt +     3*nComps*own], Sfssf[3*cmpt + 0]);
            atomicAdd(&gGrad[3*cmpt + 1 + 3*nComps*own], Sfssf[3*cmpt + 1]);
            atomicAdd(&gGrad[3*cmpt + 2 + 3*nComps*own], Sfssf[3*cmpt + 2]);
        }
    }
}

template<int nComps>
__global__
void cudaCorrectGaussGradBoundary
(
    const int            nPatchFaces,
    const double * const Sf,
    const double * const magSf,
    const double * const snGrad,
          double * const gGradbf
)
{
    int facei = blockIdx.x * blockDim.x + threadIdx.x;
    if (facei < nPatchFaces)
    {
        double magSfInverse = 1.0/magSf[facei];
        double nx = Sf[3*facei+0]*magSfInverse;
        double ny = Sf[3*facei+1]*magSfInverse;
        double nz = Sf[3*facei+2]*magSfInverse;

        for (int cmpt=0; cmpt<nComps; ++cmpt)
        {
            double gGradbfDotN = gGradbf[(3*facei+0)*nComps+cmpt]*nx;
            gGradbfDotN += gGradbf[(3*facei+1)*nComps+cmpt]*ny;
            gGradbfDotN += gGradbf[(3*facei+2)*nComps+cmpt]*nz;

            gGradbf[(3*facei+0)*nComps+cmpt] += nx*(snGrad[nComps*facei+cmpt] - gGradbfDotN);
            gGradbf[(3*facei+1)*nComps+cmpt] += ny*(snGrad[nComps*facei+cmpt] - gGradbfDotN);
            gGradbf[(3*facei+2)*nComps+cmpt] += nz*(snGrad[nComps*facei+cmpt] - gGradbfDotN);
        }
    }
}

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

namespace Foam
{

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

namespace fv
{

// * * * * * * * * * * * *  Public Member Functions * * * * * * * * * * * *  //

template<class Type>
void cudaGaussGradExecutor::computeGaussGradInternal
(
    const label nFaces,
    const deviceField<label>& owner,
    const deviceField<label>& neighbour,
    const deviceField<vector>& Sf,
    const deviceField<Type>& issf,
    deviceField<typename outerProduct<vector, Type>::type>& igGrad
) const
{
    const label nComps = pTraits<Type>::nComponents;
    int numBlocks = (nFaces + NUM_THREADS_PER_BLOCK - 1) / NUM_THREADS_PER_BLOCK;
    cudaComputeGaussGradInternal<nComps><<<numBlocks, NUM_THREADS_PER_BLOCK>>>
    (
        nFaces,
        owner.cdata(),
        neighbour.cdata(),
        reinterpret_cast<const double *>(Sf.cdata()),
        reinterpret_cast<const double *>(issf.cdata()),
        reinterpret_cast<double *>(igGrad.data())
    );
    CHECK_LAST_CUDA_ERROR();
    return;
}

template<class Type>
void cudaGaussGradExecutor::computeGaussGradBoundary
(
    const label beginFace,
    const label patchSize,
    const deviceField<label>& owner,
    const deviceField<vector>& pSf,
    const deviceField<Type>& pssf,
    deviceField<typename outerProduct<vector, Type>::type>& igGrad
) const
{
    const label nComps = pTraits<Type>::nComponents;
    if (patchSize)
    {
        int numBlocks = (patchSize + NUM_THREADS_PER_BLOCK - 1) / NUM_THREADS_PER_BLOCK;
        cudaComputeGaussGradBoundary<nComps><<<numBlocks, NUM_THREADS_PER_BLOCK>>>
        (
            beginFace,
            patchSize,
            owner.cdata(),
            reinterpret_cast<const double *>(pSf.cdata()),
            reinterpret_cast<const double*>(pssf.cdata()),
            reinterpret_cast<double *>(igGrad.data())
        );
        CHECK_LAST_CUDA_ERROR();
    }
    return;
}

template<class Type>
void cudaGaussGradExecutor::correctGaussGradBoundary
(
    const label patchSize,
    const deviceField<vector>& Sf,
    const deviceField<scalar>& magSf,
    const deviceField<Type>& snGrad,
    deviceField<typename outerProduct<vector, Type>::type>& pgGradbf
) const
{
    if (patchSize)
    {
        const label nComps = pTraits<Type>::nComponents;
        int numBlocks = (patchSize + NUM_THREADS_PER_BLOCK - 1) / NUM_THREADS_PER_BLOCK;
        cudaCorrectGaussGradBoundary<nComps><<<numBlocks, NUM_THREADS_PER_BLOCK>>>
        (
            patchSize,
            reinterpret_cast<const double *>(Sf.cdata()),
            magSf.cdata(),
            reinterpret_cast<const double *>(snGrad.cdata()),
            reinterpret_cast<double *>(pgGradbf.data())
        );
        CHECK_LAST_CUDA_ERROR();
    }
    return;
}

// * * * * * * * * * * * *  Explicit instantiations * * * * * * * * * * * *  //

#define makecudaGaussGradExecutor(Type)                                  \
    template void cudaGaussGradExecutor::computeGaussGradInternal<Type>  \
    (                                                                    \
        const label nFaces,                                              \
        const deviceField<label>& owner,                                 \
        const deviceField<label>& neighbour,                             \
        const deviceField<vector>& Sf,                                   \
        const deviceField<Type>& issf,                                   \
        deviceField<typename outerProduct<vector, Type>::type>& igGrad   \
    ) const;                                                             \
    template void cudaGaussGradExecutor::computeGaussGradBoundary<Type>  \
    (                                                                    \
        const label beginFace,                                           \
        const label endFace,                                             \
        const deviceField<label>& owner,                                 \
        const deviceField<vector>& pSf,                                  \
        const deviceField<Type>& pssf,                                   \
        deviceField<typename outerProduct<vector, Type>::type>& igGrad   \
    ) const;                                                             \
    template void cudaGaussGradExecutor::correctGaussGradBoundary<Type>  \
    (                                                                    \
        const label patchSize,                                           \
        const deviceField<vector>& Sf,                                   \
        const deviceField<scalar>& magSf,                                \
        const deviceField<Type>& snGrad,                                 \
        deviceField<typename outerProduct<vector, Type>::type>& pgGradbf \
    ) const;

makecudaGaussGradExecutor(scalar)
makecudaGaussGradExecutor(vector)

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

} // End namespace fv

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

} // End namespace Foam

// ************************************************************************* //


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

#include "cudaFixedMeanPatchFieldExecutor.H"
#include "kernels.H"
#include "global.cuh"

// * * * * * * * * * * * * * * * * CUDA Kernels  * * * * * * * * * * * * * * //

//template <int nComps>
//__global__
//void cudaCopyInternalToBoundary
//(
//    const int            beginFace,
//    const int            endFace,
//    const int    * const owner,
//    const double * const vf,
//          double * const sf
//)
//{
//    // Computation
//    int nBoundaryFaces = endFace - beginFace;
//    int facei = blockIdx.x * blockDim.x + threadIdx.x;
//    if (facei < nBoundaryFaces)
//    {
//        int globFacei = facei + beginFace;
//        for (int cmpt = 0; cmpt < nComps; ++cmpt)
//        {
//            sf[cmpt + facei*nComps] = vf[cmpt + owner[globFacei]*nComps];
//        }
//    }
//}

template <int nComps>
__global__
void cudaFixedMeanCalculation
(
    const int            sizeNV,
    const double * const magSf,
    const double * const NV,
          double * const meanDen,
          double * const meanNum
)
{
    __shared__ double tempNum[NUM_THREADS_PER_BLOCK*nComps];
    __shared__ double tempDen[NUM_THREADS_PER_BLOCK];
    int ni    = blockIdx.x * blockDim.x + threadIdx.x;
    int niLoc = threadIdx.x;
    for (int j=0; j<nComps;j++)
    {
        tempNum[niLoc*nComps+j] = 0.0;
    }
    tempDen[niLoc] = 0.0;

    if (ni < sizeNV)
    {
        tempDen[niLoc] = magSf[ni];
        for (int j=0; j<nComps;j++)
        {
            tempNum[niLoc*nComps+j] = magSf[ni]*NV[ni*nComps+j];
        }

        __syncthreads();

        if (niLoc == 0)
        {
            double sumNum[nComps];
            for (int j=0; j<nComps;j++)
            {
                sumNum[j] = 0.0;
            }
            double sumDen = 0;
            for (int iThread = 0; iThread < NUM_THREADS_PER_BLOCK; ++iThread)
            {
                sumDen += tempDen[iThread];
                for (int j=0; j<nComps;j++)
                {
                    sumNum[j] += tempNum[iThread*nComps+j];
                }
            }
            atomicAdd(meanDen, sumDen);
            for (int j=0; j<nComps;j++)
            {
                atomicAdd(&meanNum[j], sumNum[j]);
            }
        }
    }
}

template <int nComps>
__global__
void cudaNVUpdate
(
    const int            sizeNV,
    const double * const meanValue,
    const double * const meanValuePsi,
          double * const NV
)
{
    int ni = blockIdx.x * blockDim.x + threadIdx.x;
    if (ni < sizeNV)
    {
        for (int j=0; j<nComps; ++j)
        {
            NV[ni*nComps+j] += (meanValue[j] - meanValuePsi[j]);
        }
    }
}

// * * * * * * * * * * * * Public Member Functions * * * * * * * * * * * * * //

template <typename T>
void Foam::cudaFixedMeanPatchFieldExecutor::fixedMeanCalculation
(
    const int sizeNV,
    const deviceField<scalar>& magSf,
    const deviceField<T>& newValues,
    deviceField<scalar>& meanValuePsiNum,
    deviceField<scalar>& meanValuePsiDen
) const
{
    const label nComps = pTraits<T>::nComponents;
    int numBlocks = sizeNV / NUM_THREADS_PER_BLOCK + (sizeNV % NUM_THREADS_PER_BLOCK > 0 ? 1 : 0);
    if (sizeNV > 0)
    {
        cudaFixedMeanCalculation<nComps><<<numBlocks, NUM_THREADS_PER_BLOCK>>>
        (
            sizeNV,
            magSf.cdata(),
            reinterpret_cast<const double*>(newValues.cdata()),
            meanValuePsiDen.data(),
            meanValuePsiNum.data()
        );
        CHECK_LAST_CUDA_ERROR();
        deviceSynchronize();
    }
    return;
}

template <typename T>
void Foam::cudaFixedMeanPatchFieldExecutor::NVUpdate
(
    const int sizeNV,
    const deviceField<scalar>& meanValueDevice,
    const deviceField<scalar>& meanValuePsi,
    deviceField<T>& newValues
) const
{
    const label nComps = pTraits<T>::nComponents;
    int numBlocks = sizeNV / NUM_THREADS_PER_BLOCK + (sizeNV % NUM_THREADS_PER_BLOCK > 0 ? 1 : 0);
    if (sizeNV > 0)
    {
        cudaNVUpdate<nComps><<<numBlocks, NUM_THREADS_PER_BLOCK>>>
        (
            sizeNV,
            meanValueDevice.cdata(),
            meanValuePsi.cdata(),
            reinterpret_cast<double*>(newValues.data())
        );
        CHECK_LAST_CUDA_ERROR();
        deviceSynchronize();
    }
    return;
}

// * * * * * * * * * * * * * Explicit instantiations  * * * * * * * * * * * //

#define makeCudaFixedMeanPatchFieldExecutor(T)                                   \
    template void Foam::cudaFixedMeanPatchFieldExecutor::fixedMeanCalculation<T> \
    (                                                                            \
        const int sizeNV,                                                        \
        const deviceField<scalar>& magSf,                                        \
        const deviceField<T>& newValues,                                         \
        deviceField<scalar>& meanValuePsiNum,                                    \
        deviceField<scalar>& meanValuePsiDen                                     \
    ) const;                                                                     \
    template void Foam::cudaFixedMeanPatchFieldExecutor::NVUpdate<T>             \
    (                                                                            \
        const int sizeNV,                                                        \
        const deviceField<scalar>& meanValueDevice,                              \
        const deviceField<scalar>& meanValuePsi,                                 \
        deviceField<T>& newValues                                                \
    ) const;

makeCudaFixedMeanPatchFieldExecutor(Foam::scalar)
makeCudaFixedMeanPatchFieldExecutor(Foam::vector)
makeCudaFixedMeanPatchFieldExecutor(Foam::tensor)

// ************************************************************************* //


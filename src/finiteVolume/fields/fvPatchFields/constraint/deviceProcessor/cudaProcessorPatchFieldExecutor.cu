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

#include "cudaProcessorPatchFieldExecutor.H"
#include "deviceProcessorPatchField.H"
#include "deviceMesh.H"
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
void cudaCopyInternalToBuffer
(
    const int            beginFace,
    const int            nBoundaryFaces,
    const int    * const owners,
    const double * const vf,
          double * const buf
)
{
    // Computation
    int facei = blockIdx.x * blockDim.x + threadIdx.x;
    if (facei < nBoundaryFaces)
    {
        int own = owners[facei + beginFace];
        for(int cmpt = 0; cmpt < nComps; ++cmpt)
        {
            buf[cmpt + facei*nComps] = vf[cmpt + own*nComps];
        }
    }
}

__global__
void cudaInterfaceMatrixResultAdd
(
    const int beginFace,
    const int nBoundaryFaces,
    const int * const owners,
    const double * const coeffs,
    const double * const recvBuf,
          double * const result
)
{
    int facei = blockIdx.x * blockDim.x + threadIdx.x;
    if (facei < nBoundaryFaces)
    {
        // Extract indices
        int own = owners[facei + beginFace];

        atomicAdd(&result[own], coeffs[facei]*recvBuf[facei]);
    }
}

__global__
void cudaInterfaceMatrixResultSubtract
(
    const int beginFace,
    const int nBoundaryFaces,
    const int * const owners,
    const double * const coeffs,
    const double * const recvBuf,
          double * const result
)
{
    int facei = blockIdx.x * blockDim.x + threadIdx.x;
    if (facei < nBoundaryFaces)
    {
        // Extract indices
        int own = owners[facei + beginFace];

        atomicAdd(&result[own], -coeffs[facei]*recvBuf[facei]);
    }
}

// * * * * * * * * * * * * Public Member Functions * * * * * * * * * * * * * //

template<typename T>
void Foam::cudaProcessorPatchFieldExecutor::copyInternalToBuffer
(
    const deviceProcessorPatchField<T>& patchField,
    const deviceField<scalar>& psiInternal,
    deviceField<scalar>& scalarSendBuf
) const
{
    const label nComps = pTraits<scalar>::nComponents;
    int numBlocks = (patchField.size() + NUM_THREADS_PER_BLOCK - 1) / NUM_THREADS_PER_BLOCK;
    cudaCopyInternalToBuffer<nComps><<<numBlocks, NUM_THREADS_PER_BLOCK>>>
    (
        patchField.begin(),
        patchField.size(),
        patchField.mesh().owner().cdata(),
        reinterpret_cast<const double *>(psiInternal.cdata()),
        reinterpret_cast<double *>(scalarSendBuf.data())
    );
    CHECK_LAST_CUDA_ERROR();
    deviceSynchronize();
    return;
}

template<typename T>
void Foam::cudaProcessorPatchFieldExecutor::interfaceMatrixResultAdd
(
    const deviceProcessorPatchField<T>& patchField,
    const deviceField<scalar>& coeffs,
    const deviceField<scalar>& scalarRecvBuf,
    deviceField<scalar>& result
) const
{
    const label nBoundaryFaces = patchField.size();
    if (nBoundaryFaces)
    {
        int numBlocks = (nBoundaryFaces + NUM_THREADS_PER_BLOCK - 1) / NUM_THREADS_PER_BLOCK;
        cudaInterfaceMatrixResultAdd<<<numBlocks, NUM_THREADS_PER_BLOCK>>>
        (
            patchField.begin(),
            nBoundaryFaces,
            patchField.mesh().owner().cdata(),
            reinterpret_cast<const double *>(coeffs.cdata()),
            reinterpret_cast<const double *>(scalarRecvBuf.cdata()),
            reinterpret_cast<double *>(result.data())
        );
        CHECK_LAST_CUDA_ERROR();
    }
    return;
}

template<typename T>
void Foam::cudaProcessorPatchFieldExecutor::interfaceMatrixResultSubtract
(
    const deviceProcessorPatchField<T>& patchField,
    const deviceField<scalar>& coeffs,
    const deviceField<scalar>& scalarRecvBuf,
    deviceField<scalar>& result
) const
{
    const label nBoundaryFaces = patchField.size();
    if (nBoundaryFaces)
    {
        int numBlocks = (nBoundaryFaces + NUM_THREADS_PER_BLOCK - 1) / NUM_THREADS_PER_BLOCK;
        cudaInterfaceMatrixResultSubtract<<<numBlocks, NUM_THREADS_PER_BLOCK>>>
        (
            patchField.begin(),
            nBoundaryFaces,
            patchField.mesh().owner().cdata(),
            reinterpret_cast<const double *>(coeffs.cdata()),
            reinterpret_cast<const double *>(scalarRecvBuf.cdata()),
            reinterpret_cast<double *>(result.data())
        );
        CHECK_LAST_CUDA_ERROR();
    }
    return;
}

// * * * * * * * * * * * * * Explicit instantiations  * * * * * * * * * * * //

#define makeCudaProcessorPatchFieldExecutor(T)                                   \
    template                                                                     \
    void Foam::cudaProcessorPatchFieldExecutor::copyInternalToBuffer<T>          \
    (                                                                            \
        const deviceProcessorPatchField<T>& patchField,                          \
        const deviceField<scalar>& psiInternal,                                  \
        deviceField<scalar>& scalarSendBuf                                       \
    ) const;                                                                     \
    template                                                                     \
    void Foam::cudaProcessorPatchFieldExecutor::interfaceMatrixResultAdd<T>      \
    (                                                                            \
        const deviceProcessorPatchField<T>& patchField,                          \
        const deviceField<scalar>& coeffs,                                       \
        const deviceField<scalar>& scalarRecvBuf,                                \
        deviceField<scalar>& result                                              \
    ) const;                                                                     \
    template                                                                     \
    void Foam::cudaProcessorPatchFieldExecutor::interfaceMatrixResultSubtract<T> \
    (                                                                            \
        const deviceProcessorPatchField<T>& patchField,                          \
        const deviceField<scalar>& coeffs,                                       \
        const deviceField<scalar>& scalarRecvBuf,                                \
        deviceField<scalar>& result                                              \
    ) const;

makeCudaProcessorPatchFieldExecutor(Foam::scalar)
makeCudaProcessorPatchFieldExecutor(Foam::vector)
makeCudaProcessorPatchFieldExecutor(Foam::tensor)

// ************************************************************************* //


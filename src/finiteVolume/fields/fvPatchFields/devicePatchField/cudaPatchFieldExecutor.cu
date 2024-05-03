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

#include "cudaPatchFieldExecutor.H"
#include "devicePatchField.H"
#include "deviceMesh.H"
#include "deviceGeometricField.H"
#include "kernels.H"
#include "global.cuh"

// * * * * * * * * * * * * * * * * CUDA Kernels  * * * * * * * * * * * * * * //

template <int nComps>
__global__
void cudaComputeGradientOnBoundaryFace
(
    const int            beginFace,
    const int            nBoundaryFaces,
    const int    * const owner,
    const double * const deltaCoeffs,
    const double * const patchFld,
    const double * const internalFld,
          double * const gradFld
)
{
    // Computation
    int facei = blockIdx.x * blockDim.x + threadIdx.x;
    if (facei < nBoundaryFaces)
    {
        int globFacei = facei + beginFace;
        for (int cmpt = 0; cmpt < nComps; ++cmpt)
        {
            gradFld[nComps*facei+cmpt] = deltaCoeffs[facei]*
            (
                patchFld[nComps*facei+cmpt] - internalFld[nComps*owner[globFacei]+cmpt]
            );
        }
    }
}

template <int nComps>
__global__
void cudaComputePatchInternalField
(
    const int            beginFace,
    const int            nBoundaryFaces,
    const int    * const owner,
    const double * const internalFld,
          double * const pfld
)
{
    // Computation
    int facei = blockIdx.x * blockDim.x + threadIdx.x;
    if (facei < nBoundaryFaces)
    {
        int globFacei = facei + beginFace;
        for (int cmpt = 0; cmpt < nComps; ++cmpt)
        {
            pfld[nComps*facei+cmpt] = internalFld[nComps*owner[globFacei]+cmpt];
        }
    }
}

// * * * * * * * * * * * * Public Member Functions * * * * * * * * * * * * * //

template <typename T>
void Foam::cudaPatchFieldExecutor::computeGradientOnBoundaryFace
(
    const devicePatchField<T>& patchField,
    deviceField<T>& fld
) const
{
    const label nComps = pTraits<T>::nComponents;
    int beginFace = patchField.patch().begin();
    int nBoundaryFaces = patchField.patch().size();
    int numBlocks = (nBoundaryFaces + NUM_THREADS_PER_BLOCK - 1) / NUM_THREADS_PER_BLOCK;
    if (numBlocks)
    {
        cudaComputeGradientOnBoundaryFace<nComps><<<numBlocks, NUM_THREADS_PER_BLOCK>>>
        (
            beginFace,
            nBoundaryFaces,
            patchField.mesh().owner().cdata(),
            patchField.mesh().deltaCoeffs().boundaryField()[patchField.patch().index()].cdata(),
            reinterpret_cast<const double *>(patchField.cdata()),
            reinterpret_cast<const double *>(patchField.internalField().cdata()),
            reinterpret_cast<double *>(fld.data())
        );
        CHECK_LAST_CUDA_ERROR();
        deviceSynchronize();
    }
    return;
}

template <typename T>
void Foam::cudaPatchFieldExecutor::computePatchInternalField
(
    const devicePatchField<T>& patchField,
    const deviceField<T>& internalField,
    deviceField<T>& pfld
) const
{
    const label nComps = pTraits<T>::nComponents;
    const int beginFace = patchField.patch().begin();
    const int nBoundaryFaces = patchField.patch().size();
    const int numBlocks = (nBoundaryFaces + NUM_THREADS_PER_BLOCK - 1) / NUM_THREADS_PER_BLOCK;
    if (numBlocks)
    {
        cudaComputePatchInternalField<nComps><<<numBlocks, NUM_THREADS_PER_BLOCK>>>
        (
            beginFace,
            nBoundaryFaces,
            patchField.mesh().owner().cdata(),
            reinterpret_cast<const double *>(internalField.cdata()),
            reinterpret_cast<double *>(pfld.data())
        );
        CHECK_LAST_CUDA_ERROR();
        deviceSynchronize();
    }
    return;
}

// * * * * * * * * * * * * * Explicit instantiations  * * * * * * * * * * * //

#define makeCudaPatchFieldExecutor(T)                                            \
    template void Foam::cudaPatchFieldExecutor::computeGradientOnBoundaryFace<T> \
    (                                                                            \
        const devicePatchField<T>& patchField,                                   \
        deviceField<T>& fld                                                      \
    ) const;                                                                     \
    template void Foam::cudaPatchFieldExecutor::computePatchInternalField<T>     \
    (                                                                            \
        const devicePatchField<T>& patchField,                                   \
        const deviceField<T>& internalField,                                     \
        deviceField<T>& pfld                                                     \
    ) const;

makeCudaPatchFieldExecutor(Foam::scalar)
makeCudaPatchFieldExecutor(Foam::vector)
makeCudaPatchFieldExecutor(Foam::tensor)

// ************************************************************************* //


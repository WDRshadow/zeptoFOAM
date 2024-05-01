/*---------------------------------------------------------------------------*\
  =========                 |
  \\      /  F ield         | OpenFOAM: The Open Source CFD Toolbox
   \\    /   O peration     |
    \\  /    A nd           | www.openfoam.com
     \\/     M anipulation  |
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

#include "deviceField.H"
#include "devicePatchField.C"
#include "global.cuh"
#include "kernels.H"
#include "deviceMesh.H"
#include "deviceGeometricField.H"

// * * * * * * * * * * * * * * * * CUDA Kernels  * * * * * * * * * * * * * * //

template <int nComps>
__global__
void cudaComputeGradientOnBoundaryFace
(
    const int            beginFace,
    const int            endFace,
    const int    * const owner,
    const double * const deltaCoeffs,
    const double * const patchFld,
    const double * const internalFld,
          double * const gradFld
)
{
    // Computation
    int nBoundaryFaces = endFace - beginFace;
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
    const int            endFace,
    const int    * const owner,
    const double * const internalFld,
          double * const pfld
)
{
    // Computation
    int nBoundaryFaces = endFace - beginFace;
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

// * * * * * * * * * * * *  Public Member Functions * * * * * * * * * * * *  //

template <typename T>
Foam::tmp<Foam::deviceField<T>> Foam::devicePatchField<T>::snGrad() const
{
    tmp<deviceField<T>> tfld
    (
        new deviceField<T>
        {
            this->patch().size()
        }
    );
    const label nComps = pTraits<T>::nComponents;
    int beginFace = this->patch().begin();
    int endFace = this->patch().end();
    int numBlocks       = (endFace - beginFace + NUM_THREADS_PER_BLOCK) / NUM_THREADS_PER_BLOCK;
    if (numBlocks)
    {
        cudaComputeGradientOnBoundaryFace<nComps><<<numBlocks, NUM_THREADS_PER_BLOCK>>>
        (
            beginFace,
            endFace,
            this->mesh().owner().cdata(),
            this->mesh().deltaCoeffs().boundaryField()[this->patch().index()].cdata(),
            reinterpret_cast<const double *>(this->cdata()),
            reinterpret_cast<const double *>(this->internalField().cdata()),
            reinterpret_cast<double *>(tfld.ref().data())
        );
        CHECK_LAST_CUDA_ERROR();
        deviceSynchronize();
    }
    return tfld;
}

template <typename T>
Foam::tmp<Foam::deviceField<T>> Foam::devicePatchField<T>::patchInternalField() const
{
    tmp<deviceField<T>> tpfld
    (
        new deviceField<T>
        (
            this->patch().size()
        )
    );
    deviceField<T>& pfld = tpfld.ref();

    const label nComps = pTraits<T>::nComponents;
    const int beginFace = this->patch().begin();
    const int endFace = this->patch().end();
    const int numBlocks = (endFace - beginFace + NUM_THREADS_PER_BLOCK) / NUM_THREADS_PER_BLOCK;
    if (numBlocks)
    {
        cudaComputePatchInternalField<nComps><<<numBlocks, NUM_THREADS_PER_BLOCK>>>
        (
            beginFace,
            endFace,
            this->mesh().owner().cdata(),
            reinterpret_cast<const double *>(this->internalField().cdata()),
            reinterpret_cast<double *>(pfld.data())
        );
        CHECK_LAST_CUDA_ERROR();
        deviceSynchronize();
    }
    return tpfld;
}

// * * * * * * * * * * * *  Explicit instantiations * * * * * * * * * * * *  //

template class Foam::devicePatchField<Foam::scalar>;
template class Foam::devicePatchField<Foam::vector>;
template class Foam::devicePatchField<Foam::tensor>;

// ************************************************************************* //

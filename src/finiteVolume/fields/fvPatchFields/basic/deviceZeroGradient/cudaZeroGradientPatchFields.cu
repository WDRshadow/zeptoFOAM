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

#include "cudaField.H"
#include "global.cuh"
#include "kernels.H"
#include "deviceZeroGradientPatchField.C"

// * * * * * * * * * * * * * * * * CUDA Kernels  * * * * * * * * * * * * * * //

template <int nComps>
__global__
void cudaCopyInternalToBoundary
(
    const int            beginFace,
    const int            endFace,
    const int    * const owner,
    const double * const vf,
          double * const sf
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
            sf[cmpt + facei*nComps] = vf[cmpt + owner[globFacei]*nComps];
        }
    }
}

// * * * * * * * * * * * *  Public Member Functions * * * * * * * * * * * *  //

//- Evaluate the patch field, sets updated() to false
template <template<class> class deviceField, typename T>
void Foam::deviceZeroGradientPatchField<deviceField, T>::evaluate
(
    // const Pstream::commsTypes commsType =
    //     Pstream::commsTypes::blocking
)
{
    if (!this->updated())
    {
        this->updateCoeffs();
    }

    const label nComps = pTraits<T>::nComponents;
    int beginFace = this->patch().begin();
    int endFace = this->patch().end();
    int numBlocks       = (endFace - beginFace + NUM_THREADS_PER_BLOCK) / NUM_THREADS_PER_BLOCK;
    cudaCopyInternalToBoundary<nComps><<<numBlocks, NUM_THREADS_PER_BLOCK>>>
    (
        beginFace,
        endFace,
        this->mesh().owner().cdata(),
        reinterpret_cast<const double *>(this->internalField().cdata()),
        reinterpret_cast<double *>(this->data())
    );
    CHECK_LAST_CUDA_ERROR();
    deviceSynchronize();
    devicePatchField<deviceField, T>::evaluate();
    return;
}

// * * * * * * * * * * * *  Explicit instantiations * * * * * * * * * * * *  //

template class Foam::deviceZeroGradientPatchField<Foam::cudaField, Foam::scalar>;
template class Foam::deviceZeroGradientPatchField<Foam::cudaField, Foam::vector>;
template class Foam::deviceZeroGradientPatchField<Foam::cudaField, Foam::tensor>;

// ************************************************************************* //

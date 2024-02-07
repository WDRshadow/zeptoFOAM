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
#include "deviceProcessorPatchField.C"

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

__global__
void cudaCopyInternalToBuffer
(
    const int            beginFace,
    const int            endFace,
    const int    * const owner,
    const double * const vf,
          double * const buf
)
{
    // Computation
    int nBoundaryFaces = endFace - beginFace;
    int facei = blockIdx.x * blockDim.x + threadIdx.x;
    if (facei < nBoundaryFaces)
    {
        int globFacei = facei + beginFace;
        buf[facei] = vf[owner[globFacei]];
    }
}

// * * * * * * * * * * * *  Public Member Functions * * * * * * * * * * * *  //


template <template<class> class deviceField, typename T>
void Foam::deviceProcessorPatchField<deviceField,T>::initInterfaceMatrixUpdate
(
    deviceField<scalar>&,
    const bool add,
    //const lduAddressing& lduAddr,
    const label patchId,
    const deviceField<scalar>& psiInternal,
    const deviceField<scalar>&,
    const direction,
    const Pstream::commsTypes commsType
) const
{
    //this->patch().patchInternalField(psiInternal, scalarSendBuf_);

    //const labelUList& faceCells = lduAddr.patchAddr(patchId);

    const int beginFace = this->begin();
    const int endFace = this->end();
    const int* owners = this->mesh().owner().cdata();
    scalarSendBuf_.resize_nocopy(this->patch().size());
    int numBlocks = (endFace - beginFace + 1) / NUM_THREADS_PER_BLOCK + 1;
    cudaCopyInternalToBuffer<<<numBlocks, NUM_THREADS_PER_BLOCK>>>
    (
        beginFace,
        endFace,
        owners,
        reinterpret_cast<const double *>(psiInternal.cdata()),
        reinterpret_cast<double *>(scalarSendBuf_.data())
    );
    CHECK_LAST_CUDA_ERROR();
    deviceSynchronize();

    if
    (
        commsType == UPstream::commsTypes::nonBlocking
     && !UPstream::floatTransfer
    )
    {
        // Fast path.
        //if (debug && !this->all_ready())
        //{
        //    FatalErrorInFunction
        //        << "Outstanding request(s) on patch " << procPatch_.name()
        //        << abort(FatalError);
        //}

        scalarRecvBuf_.resize_nocopy(scalarSendBuf_.size());

        recvRequest_ = UPstream::nRequests();
        UIPstream::read
        (
            UPstream::commsTypes::nonBlocking,
            procPatch_.neighbProcNo(),
            scalarRecvBuf_.data_bytes(),
            scalarRecvBuf_.size_bytes(),
            procPatch_.tag(),
            procPatch_.comm()
        );

        sendRequest_ = UPstream::nRequests();
        UOPstream::write
        (
            UPstream::commsTypes::nonBlocking,
            procPatch_.neighbProcNo(),
            scalarSendBuf_.cdata_bytes(),
            scalarSendBuf_.size_bytes(),
            procPatch_.tag(),
            procPatch_.comm()
        );
    }
    else
    {
        procPatch_.compressedSend(commsType, scalarSendBuf_);
    }
    this->updatedMatrix(false);
}

template <template<class> class deviceField, typename T>
void Foam::deviceProcessorPatchField<deviceField,T>::updateInterfaceMatrix
(
    deviceField<scalar>& result,
    const bool add,
    //const lduAddressing& lduAddr,
    const label patchId,
    const deviceField<scalar>&,
    const deviceField<scalar>& coeffs,
    const direction cmpt,
    const Pstream::commsTypes commsType
) const
{
}


////- Evaluate the patch field, sets updated() to false
//template <template<class> class deviceField, typename T>
//void Foam::deviceZeroGradientPatchField<deviceField, T>::evaluate
//(
//    // const Pstream::commsTypes commsType =
//    //     Pstream::commsTypes::blocking
//)
//{
//    if (!this->updated())
//    {
//        this->updateCoeffs();
//    }
//
//    const label nComps = pTraits<T>::nComponents;
//    int beginFace = this->patch().begin();
//    int endFace = this->patch().end();
//    int numBlocks       = (endFace - beginFace + 1) / NUM_THREADS_PER_BLOCK + 1;
//    cudaCopyInternalToBoundary<nComps><<<numBlocks, NUM_THREADS_PER_BLOCK>>>
//    (
//        beginFace,
//        endFace,
//        this->mesh().owner().cdata(),
//        reinterpret_cast<const double *>(this->internalField().cdata()),
//        reinterpret_cast<double *>(this->data())
//    );
//    CHECK_LAST_CUDA_ERROR();
//    deviceSynchronize();
//    devicePatchField<deviceField, T>::evaluate();
//    return;
//}



// * * * * * * * * * * * *  Explicit instantiations * * * * * * * * * * * *  //

template class Foam::deviceProcessorPatchField<Foam::cudaField, Foam::scalar>;
template class Foam::deviceProcessorPatchField<Foam::cudaField, Foam::vector>;
template class Foam::deviceProcessorPatchField<Foam::cudaField, Foam::tensor>;

// ************************************************************************* //

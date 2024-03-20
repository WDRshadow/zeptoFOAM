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

template <int nComps>
__global__
void cudaCopyInternalToBuffer
(
    const int            beginFace,
    const int            endFace,
    const int    * const owners,
    const double * const vf,
          double * const buf
)
{
    // Computation
    int nBoundaryFaces = endFace - beginFace;
    int facei = blockIdx.x * blockDim.x + threadIdx.x;
    if (facei < nBoundaryFaces)
    {
        int own = owners[facei+beginFace];
        for(int cmpt=0; cmpt < nComps; ++cmpt)
        {
            buf[cmpt+facei*nComps] = vf[cmpt+own*nComps];
        }
    }
}

__global__
void cudaInterfaceMatrixResultAdd
(
    const int beginFace,
    const int endFace,
    const int * const owners,
    const double * const coeffs,
    const double * const recvBuf,
          double * const result
)
{
    int iLocFace = blockIdx.x * blockDim.x + threadIdx.x;
    int facei = beginFace + iLocFace;
    if (facei < endFace)
    {
        // Extract indices
        int own = owners[facei];

        atomicAdd(&result[own], coeffs[iLocFace]*recvBuf[iLocFace]);
    }
}

__global__
void cudaInterfaceMatrixResultSubtract
(
    const int beginFace,
    const int endFace,
    const int * const owners,
    const double * const coeffs,
    const double * const recvBuf,
          double * const result
)
{
    int iLocFace = blockIdx.x * blockDim.x + threadIdx.x;
    int facei = beginFace + iLocFace;
    if (facei < endFace)
    {
        // Extract indices
        int own = owners[facei];

        atomicAdd(&result[own], -coeffs[iLocFace]*recvBuf[iLocFace]);
    }
}

// * * * * * * * * * * * *  Public Member Functions * * * * * * * * * * * *  //


template <template<class> class deviceField, typename T>
void Foam::deviceProcessorPatchField<deviceField,T>::initInterfaceMatrixUpdate
(
    deviceField<scalar>&,
    const bool add,
    //const lduAddressing& lduAddr,
    const label patchi,
    const deviceField<scalar>& psiInternal,
    const deviceField<scalar>&,
    const direction,
    const Pstream::commsTypes commsType
) const
{
    //this->patch().patchInternalField(psiInternal, scalarSendBuf_);

    //const labelUList& faceCells = lduAddr.patchAddr(patchi);

    const label nComps = pTraits<scalar>::nComponents;
    const int beginFace = this->begin();
    const int endFace = this->end();
    const int* owners = this->mesh().owner().cdata();
    scalarSendBuf_.resize_nocopy(this->patch().size());
    int numBlocks = (endFace - beginFace + 1) / NUM_THREADS_PER_BLOCK + 1;
    cudaCopyInternalToBuffer<nComps><<<numBlocks, NUM_THREADS_PER_BLOCK>>>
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
    const label patchi,
    const deviceField<scalar>&,
    const deviceField<scalar>& coeffs,
    const direction cmpt,
    const Pstream::commsTypes commsType
) const
{
    if (this->updatedMatrix())
    {
        return;
    }

    if
    (
        commsType == UPstream::commsTypes::nonBlocking
     && !UPstream::floatTransfer
    )
    {
        // Fast path: consume straight from receive buffer

        // Require receive data.
        // Only update the send request state.
        UPstream::waitRequest(recvRequest_); recvRequest_ = -1;
        if (UPstream::finishedRequest(sendRequest_)) sendRequest_ = -1;
    }

    else
    {
        NotImplemented;
    //    scalarRecvBuf_.resize_nocopy(this->size());
    //    procPatch_.compressedReceive(commsType, scalarRecvBuf_);
    }

    if (pTraits<T>::rank)
    {
        // Transform non-scalar data according to the transformation tensor
        this->transformCoupleField(scalarRecvBuf_, cmpt);
    }

    int numBlocks = (this->size() + 1) / NUM_THREADS_PER_BLOCK + 1;
    // Multiply the field by coefficients and add into the result
    bool intAdd = !add;
    if (intAdd)
    {
        cudaInterfaceMatrixResultAdd<<<numBlocks, NUM_THREADS_PER_BLOCK>>>
        (
            this->begin(),
            this->end(),
            this->mesh().owner().cdata(),
            reinterpret_cast<const double *>(coeffs.cdata()),
            reinterpret_cast<const double *>(scalarRecvBuf_.cdata()),
            reinterpret_cast<double *>(result.data())
        );
        CHECK_LAST_CUDA_ERROR();
    }
    else
    {
        cudaInterfaceMatrixResultSubtract<<<numBlocks, NUM_THREADS_PER_BLOCK>>>
        (
            this->begin(),
            this->end(),
            this->mesh().owner().cdata(),
            reinterpret_cast<const double *>(coeffs.cdata()),
            reinterpret_cast<const double *>(scalarRecvBuf_.cdata()),
            reinterpret_cast<double *>(result.data())
        );
        CHECK_LAST_CUDA_ERROR();
    }
    deviceSynchronize();
    this->updatedMatrix(true);
}

template <template<class> class deviceField, typename T>
void Foam::deviceProcessorPatchField<deviceField,T>::initInterfaceMatrixUpdate
(
     deviceField<T>& result,
     const bool add,
     //const lduAddressing& lduAddr,
     const label patchi,
     const deviceField<T>& psiInternal,
     const deviceField<scalar>& coeffs,
     const Pstream::commsTypes commsType
) const
{
    NotImplemented;
}

template <template<class> class deviceField, typename T>
void Foam::deviceProcessorPatchField<deviceField,T>::updateInterfaceMatrix
(
    deviceField<T>& result,
    const bool add,
    //const lduAddressing& lduAddr,
    const label patchi,
    const deviceField<T>&,
    const deviceField<scalar>& coeffs,
    const Pstream::commsTypes commsType
) const
{
    NotImplemented;
}

template <template<class> class deviceField, typename T>
void Foam::deviceProcessorPatchField<deviceField, T>::initEvaluate
(
     const Pstream::commsTypes commsType
)
{
    if (UPstream::parRun())
    {
        const label nComps = pTraits<T>::nComponents;
        const int beginFace = this->begin();
        const int endFace = this->end();
        const int* owners = this->mesh().owner().cdata();
        sendBuf_.resize_nocopy(this->patch().size());
        int numBlocks = (endFace - beginFace + 1) / NUM_THREADS_PER_BLOCK + 1;
        cudaCopyInternalToBuffer<nComps><<<numBlocks, NUM_THREADS_PER_BLOCK>>>
        (
            beginFace,
            endFace,
            owners,
            reinterpret_cast<const double *>(this->internalField().cdata()),
            reinterpret_cast<double *>(sendBuf_.data())
        );
        CHECK_LAST_CUDA_ERROR();
        deviceSynchronize();
        if
        (
            commsType == UPstream::commsTypes::nonBlocking
         && (std::is_integral<T>::value || !UPstream::floatTransfer)
        )
        {
            if (!is_contiguous<T>::value)
            {
                FatalErrorInFunction
                    << "Invalid for non-contiguous data types"
                    << abort(FatalError);
            }

            // Receive straight into *this
            this->resize_nocopy(sendBuf_.size());

            recvRequest_ = UPstream::nRequests();
            UIPstream::read
            (
                UPstream::commsTypes::nonBlocking,
                procPatch_.neighbProcNo(),
                this->data_bytes(),
                this->size_bytes(),
                procPatch_.tag(),
                procPatch_.comm()
            );

            sendRequest_ = UPstream::nRequests();
            UOPstream::write
            (
                UPstream::commsTypes::nonBlocking,
                procPatch_.neighbProcNo(),
                sendBuf_.cdata_bytes(),
                sendBuf_.size_bytes(),
                procPatch_.tag(),
                procPatch_.comm()
            );
        }
        else
        {
            NotImplemented;
         //   procPatch_.compressedSend(commsType, sendBuf_);
        }
    }
}
//- Evaluate the patch field
template <template<class> class deviceField, typename T>
void Foam::deviceProcessorPatchField<deviceField, T>::evaluate
(
     const Pstream::commsTypes commsType
)
{
    if (UPstream::parRun())
    {
        if
        (
            commsType == UPstream::commsTypes::nonBlocking
         && (std::is_integral<T>::value || !UPstream::floatTransfer)
        )
        {
            // Fast path: received into *this

            // Require receive data.
            // Only update the send request state.
            UPstream::waitRequest(recvRequest_); recvRequest_ = -1;
            if (UPstream::finishedRequest(sendRequest_)) sendRequest_ = -1;
        }
        else
        {
            NotImplemented;
            //procPatch_.compressedReceive<T>(commsType, *this);
        }

        if (doTransform())
        {
            //Raising error in case Type is a Tensor. Should not happen anyway in processor patch fields.
            if (pTraits<T>::rank > 1)
            {
                Info << "Tensor transformation not implemented in CUDA" << endl;
                NotImplemented;
            }

            deviceField<T>& thisField = *this;
            transform(this->forwardT(), thisField);
        }
    }
}


// * * * * * * * * * * * *  Explicit instantiations * * * * * * * * * * * *  //

template class Foam::deviceProcessorPatchField<Foam::cudaField, Foam::scalar>;
template class Foam::deviceProcessorPatchField<Foam::cudaField, Foam::vector>;
template class Foam::deviceProcessorPatchField<Foam::cudaField, Foam::tensor>;

// ************************************************************************* //

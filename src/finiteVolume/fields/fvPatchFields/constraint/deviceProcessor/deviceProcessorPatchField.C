/*---------------------------------------------------------------------------*\
-------------------------------------------------------------------------------
    Copyright (C) 2023-2024 CINECA
    Copyright (C) 2011-2017 OpenFOAM Foundation
    Copyright (C) 2019-2023 OpenCFD Ltd.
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

#include "deviceProcessorPatchField.H"
#include "deviceMesh.H"

#ifdef have_cuda
template<typename T>Foam::deviceProcessorPatchFieldExecutor Foam::deviceProcessorPatchField<T>::exec_ = cudaProcessorPatchFieldExecutor();
#else
template<typename T>Foam::deviceProcessorPatchFieldExecutor Foam::deviceProcessorPatchField<T>::exec_ = cpuProcessorPatchFieldExecutor();
#endif

namespace Foam
{

#define makeProcessorFvPatchField(Type)                                         \
                                                                                \
typedef devicePatchField<Type> devicePatchField##Type;                          \
typedef deviceProcessorPatchField<Type> deviceProcessorPatchField##Type;        \
                                                                                \
defineTemplateTypeNameAndDebugWithName                                          \
(                                                                               \
    deviceProcessorPatchField<Type>,                                            \
    "processor",                                                                \
    0                                                                           \
);                                                                              \
                                                                                \
addToRunTimeSelectionTable                                                      \
(                                                                               \
    devicePatchField##Type,                                                     \
    deviceProcessorPatchField##Type,                                            \
    word                                                                        \
);                                                                              \
                                                                                \
addToRunTimeSelectionTable                                                      \
(                                                                               \
    devicePatchField##Type,                                                     \
    deviceProcessorPatchField##Type,                                            \
    word2                                                                       \
);                                                                              \
                                                                                \
addToRunTimeSelectionTable                                                      \
(                                                                               \
    devicePatchField##Type,                                                     \
    deviceProcessorPatchField##Type,                                            \
    word3                                                                       \
);

makeProcessorFvPatchField(scalar)
makeProcessorFvPatchField(vector)
makeProcessorFvPatchField(tensor)

}

// * * * * * * * * * * * * * * * Constructors  * * * * * * * * * * * * * * * //

// Construct a specific field boundary definition by explicitly passing all the needed data.
template <typename T>
Foam::deviceProcessorPatchField<T>::deviceProcessorPatchField
(
    const devicePatch&    boundaryMeshPatch,
    const deviceField<T>& internalField,
    const deviceMesh& mesh,
    const word&           type,
    const T* srcData
):
    deviceCoupledPatchField<T>
    (
        boundaryMeshPatch,
        internalField,
        mesh,
        type,
        srcData
    ),
    procPatch_(reinterpret_cast<const deviceProcessorPatch&>(boundaryMeshPatch)),
    sendRequest_(-1),
    recvRequest_(-1)
{
}

// Construct a specific field boundary definition by explicitly passing all the needed data.
template <typename T>
Foam::deviceProcessorPatchField<T>::deviceProcessorPatchField
(
    const devicePatch&    boundaryMeshPatch,
    const deviceField<T>& internalField,
    const deviceMesh& mesh,
    const word& type,
    const dictionary& dict,
    const T* srcData
):
    deviceCoupledPatchField<T>
    (
        boundaryMeshPatch,
        internalField,
        mesh,
        type,
	dict,
        srcData
    ),
    procPatch_(reinterpret_cast<const deviceProcessorPatch&>(boundaryMeshPatch)),
    sendRequest_(-1),
    recvRequest_(-1)
{
}

// Initialize a field boundary patch. This constructor assumes that
// the boundary condition does not need internal states.
template <typename T>
Foam::deviceProcessorPatchField<T>::deviceProcessorPatchField
(
        const devicePatch&    boundaryMeshPatch,
        const deviceField<T>& internalField,
        const deviceMesh& mesh,
        const word&           type,
        const  T               value
):
    deviceCoupledPatchField<T>
    (
        boundaryMeshPatch,
        internalField,
        mesh,
        type,
        value
    ),
    procPatch_(reinterpret_cast<const deviceProcessorPatch&>(boundaryMeshPatch)),
    sendRequest_(-1),
    recvRequest_(-1)
{
}

// * * * * * * * * * * * *  Public Member Functions * * * * * * * * * * * *  //

template <typename T>
bool Foam::deviceProcessorPatchField<T>::all_ready() const
{
    return UPstream::finishedRequestPair(recvRequest_, sendRequest_);
}


template <typename T>
bool Foam::deviceProcessorPatchField<T>::ready() const
{
    const bool ok = UPstream::finishedRequest(recvRequest_);
    if (ok)
    {
        recvRequest_ = -1;
        if (UPstream::finishedRequest(sendRequest_)) sendRequest_ = -1;
    }
    return ok;
}

template <typename T>
Foam::tmp<Foam::deviceField<T>>
Foam::deviceProcessorPatchField<T>::patchNeighbourField() const
{
    //if (debug && !this->ready())
    //{
    //    FatalErrorInFunction
    //        << "Outstanding request on patch " << procPatch_.name()
    //        << abort(FatalError);
    //}
    return *this;
}

template <typename T>
Foam::tmp<Foam::deviceField<T>>
Foam::deviceProcessorPatchField<T>::snGrad
(
    const deviceField<Foam::scalar>& deltaCoeffs
) const
{
    return (*this - this->patchInternalField()())()*deltaCoeffs;
}

template <typename T>
void Foam::deviceProcessorPatchField<T>::initInterfaceMatrixUpdate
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

    scalarSendBuf_.resize_nocopy(this->patch().size());
    deviceField<scalar>& scalarSendBuf = this->scalarSendBuf_;

    std::visit([this, &psiInternal, &scalarSendBuf](const auto& exec)
                { exec.template copyInternalToBuffer<T>(*this, psiInternal, scalarSendBuf); },
                    exec_);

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

        deviceSynchronize();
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

template <typename T>
void Foam::deviceProcessorPatchField<T>::updateInterfaceMatrix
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

    const deviceField<scalar>& scalarRecvBuf = this->scalarRecvBuf_;


    // Multiply the field by coefficients and add into the result
    bool intAdd = !add;
    if (intAdd)
    {

        std::visit
        (
            [
                this,
                &coeffs,
                &scalarRecvBuf,
                &result
            ]
            (const auto& exec)
            {
                exec.template interfaceMatrixResultAdd<T>
                (
                    *this,
                    coeffs,
                    scalarRecvBuf,
                    result
                );
            },
            exec_
        );

    }
    else
    {

        std::visit
        (
            [
                this,
                &coeffs,
                &scalarRecvBuf,
                &result
            ]
            (const auto& exec)
            {
                exec.template interfaceMatrixResultSubtract<T>
                (
                    *this,
                    coeffs,
                    scalarRecvBuf,
                    result
                );
            },
            exec_
        );

    }

    this->updatedMatrix(true);

    return;
}

template <typename T>
void Foam::deviceProcessorPatchField<T>::initInterfaceMatrixUpdate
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

template <typename T>
void Foam::deviceProcessorPatchField<T>::updateInterfaceMatrix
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

template <typename T>
void Foam::deviceProcessorPatchField<T>::initEvaluate
(
     const Pstream::commsTypes commsType
)
{
    if (UPstream::parRun())
    {

        sendBuf_.resize_nocopy(this->patch().size());
        this->patchInternalField(this->internalField(), this->sendBuf_);

        /* std::visit([this, &internalField, &sendBuf](const auto& exec)
                    { exec.template copyInternalToBuffer<T>(*this, internalField, sendBuf); },
                        exec_); */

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

            deviceSynchronize();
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
    return;
}

//- Evaluate the patch field
template <typename T>
void Foam::deviceProcessorPatchField<T>::evaluate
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

// * * * * * * * * * * * * Private Member Functions  * * * * * * * * * * * * //

// * * * * * * * * * * * * * Non-member functions  * * * * * * * * * * * * * //

// * * * * * * * * * * * *  Explicit instantiations * * * * * * * * * * * *  //

template class Foam::deviceProcessorPatchField<Foam::scalar>;
template class Foam::deviceProcessorPatchField<Foam::vector>;
template class Foam::deviceProcessorPatchField<Foam::tensor>;

// ************************************************************************* //

/*---------------------------------------------------------------------------*\
  =========                 |
  \\      /  F ield         | OpenFOAM: The Open Source CFD Toolbox
   \\    /   O peration     |
    \\  /    A nd           | www.openfoam.com
     \\/     M anipulation  |
-------------------------------------------------------------------------------
    Copyright (C) 2011-2016 OpenFOAM Foundation
    Copyright (C) 2017-2022 OpenCFD Ltd.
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

#include "deviceProcessorPatchField.H"
#include "deviceMesh.H"

// * * * * * * * * * * * * * * * Constructors  * * * * * * * * * * * * * * * //

// Construct a specific field boundary definition by explicitly passing all the needed data.
template <template<class> class deviceField, typename T>
Foam::deviceProcessorPatchField<deviceField, T>::deviceProcessorPatchField
(
    const devicePatch&    boundaryMeshPatch,
    const deviceField<T>& internalField,
    const deviceMesh<deviceField>& mesh,
    const word&           type,
          T*              srcData
):
    Foam::deviceCoupledPatchField<deviceField, T>::deviceCoupledPatchField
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

// Initialize a field boundary patch. This constructor assumes that
// the boundary condition does not need internal states.
template <template<class> class deviceField, typename T>
Foam::deviceProcessorPatchField<deviceField, T>::deviceProcessorPatchField
(
        const devicePatch&    boundaryMeshPatch,
        const deviceField<T>& internalField,
        const deviceMesh<deviceField>& mesh,
        const word&           type,
              T               value
):
    Foam::deviceCoupledPatchField<deviceField, T>::deviceCoupledPatchField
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

// Default destructor for the class
template <template<class> class deviceField, typename T>
Foam::deviceProcessorPatchField<deviceField, T>::~deviceProcessorPatchField()
{
}

// * * * * * * * * * * * *  Public Member Functions * * * * * * * * * * * *  //


template <template<class> class deviceField, typename T>
bool Foam::deviceProcessorPatchField<deviceField,T>::all_ready() const
{
    return UPstream::finishedRequestPair(recvRequest_, sendRequest_);
}


template <template<class> class deviceField, typename T>
bool Foam::deviceProcessorPatchField<deviceField,T>::ready() const
{
    const bool ok = UPstream::finishedRequest(recvRequest_);
    if (ok)
    {
        recvRequest_ = -1;
        if (UPstream::finishedRequest(sendRequest_)) sendRequest_ = -1;
    }
    return ok;
}

template <template<class> class deviceField, typename T>
Foam::tmp<deviceField<T>>
Foam::deviceProcessorPatchField<deviceField,T>::patchNeighbourField() const
{
    //if (debug && !this->ready())
    //{
    //    FatalErrorInFunction
    //        << "Outstanding request on patch " << procPatch_.name()
    //        << abort(FatalError);
    //}
    return *this;
}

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
    forAll(scalarSendBuf_, facei)
    {
        scalarSendBuf_[facei] = owners[facei+beginFace];
    }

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
// * * * * * * * * * * * * Private Member Functions  * * * * * * * * * * * * //

// * * * * * * * * * * * * * Non-member functions  * * * * * * * * * * * * * //

#ifdef have_cuda
template class Foam::deviceProcessorPatchField<Foam::cudaField, Foam::scalar>;
template class Foam::deviceProcessorPatchField<Foam::cudaField, Foam::vector>;
template class Foam::deviceProcessorPatchField<Foam::cudaField, Foam::tensor>;
#else
template class Foam::deviceProcessorPatchField<Foam::cpuField, Foam::scalar>;
template class Foam::deviceProcessorPatchField<Foam::cpuField, Foam::vector>;
template class Foam::deviceProcessorPatchField<Foam::cpuField, Foam::tensor>;
#endif

// ************************************************************************* //

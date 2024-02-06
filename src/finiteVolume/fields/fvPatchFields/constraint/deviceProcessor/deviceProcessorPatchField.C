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

// * * * * * * * * * * * * Private Member Functions  * * * * * * * * * * * * //
// * * * * * * * * * * * * * Non-member functions  * * * * * * * * * * * * * //


// ************************************************************************* //

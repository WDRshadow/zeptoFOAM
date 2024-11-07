/*---------------------------------------------------------------------------*\
-------------------------------------------------------------------------------
    Copyright (C) 2023-2024 CINECA
    Copyright (C) 2011-2016 OpenFOAM Foundation
    Copyright (C) 2023 OpenCFD Ltd.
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

#include "deviceCoupledPatchField.H"
#include "deviceGeometricField.H"
#include "deviceMesh.H"

// * * * * * * * * * * * * * * * Constructors  * * * * * * * * * * * * * * * //

// Construct a specific field boundary definition by explicitly passing all the needed data.
template <typename T>
Foam::deviceCoupledPatchField<T>::deviceCoupledPatchField
(
    const devicePatch&    boundaryMeshPatch,
    const deviceField<T>& internalField,
    const deviceMesh& mesh,
    const word&           type,
    const T* srcData
):
    Foam::devicePatchField<T>::devicePatchField
    (
        boundaryMeshPatch,
        internalField,
        mesh,
        type,
        srcData
    ),
    Foam::deviceLduInterfaceField<T>::deviceLduInterfaceField()
{
}

// Construct a specific field boundary definition by explicitly passing all the needed data.
template <typename T>
Foam::deviceCoupledPatchField<T>::deviceCoupledPatchField
(
    const devicePatch&    boundaryMeshPatch,
    const deviceField<T>& internalField,
    const deviceMesh& mesh,
    const word& type,
    const dictionary& dict,
    const T* srcData
):
    Foam::devicePatchField<T>::devicePatchField
    (
        boundaryMeshPatch,
        internalField,
        mesh,
        type,
	dict,
        srcData
    ),
    Foam::deviceLduInterfaceField<T>::deviceLduInterfaceField()
{
}

// Initialize a field boundary patch. This constructor assumes that
// the boundary condition does not need internal states.
template <typename T>
Foam::deviceCoupledPatchField<T>::deviceCoupledPatchField
(
        const devicePatch&    boundaryMeshPatch,
        const deviceField<T>& internalField,
        const deviceMesh& mesh,
        const word&           type,
        const  T               value
):
    Foam::devicePatchField<T>::devicePatchField
    (
        boundaryMeshPatch,
        internalField,
        mesh,
        type,
        value
    ),
    Foam::deviceLduInterfaceField<T>::deviceLduInterfaceField()
{
}

// * * * * * * * * * * * *  Public Member Functions * * * * * * * * * * * *  //

template <typename T>
Foam::tmp<Foam::deviceField<T>> Foam::deviceCoupledPatchField<T>::gradientInternalCoeffs
(
    const deviceField<Foam::scalar>& deltaCoeffs
) const
{
    tmp<deviceField<T>> tfld
    (
        new deviceField<T>(this->size(), -pTraits<T>::one)
    );
    for (label cmpt = 0; cmpt < pTraits<T>::nComponents; ++cmpt)
    {
        tmp<deviceField<scalar>> temp_1 = tfld.ref().component(cmpt);
        temp_1.ref() *= deltaCoeffs;
        tfld.ref().replace(cmpt, temp_1.ref());
    }
    return tfld;
}


template <typename T>
Foam::tmp<Foam::deviceField<T>> Foam::deviceCoupledPatchField<T>::gradientInternalCoeffs() const
{
    NotImplemented;
    return *this;
}


template <typename T>
Foam::tmp<Foam::deviceField<T>> Foam::deviceCoupledPatchField<T>::gradientBoundaryCoeffs
(
    const deviceField<Foam::scalar>& deltaCoeffs
) const
{
    tmp<deviceField<T>> tfld
    (
        new deviceField<T>(this->size(), pTraits<T>::one)
    );
    for (label cmpt = 0; cmpt < pTraits<T>::nComponents; ++cmpt)
    {
        tmp<deviceField<scalar>> temp_1 = tfld.ref().component(cmpt);
        temp_1.ref() *= deltaCoeffs;
        tfld.ref().replace(cmpt, temp_1.ref());
    }
    return tfld;
}


template <typename T>
Foam::tmp<Foam::deviceField<T>> Foam::deviceCoupledPatchField<T>::gradientBoundaryCoeffs() const
{
    NotImplemented;
    return *this;
//    return -this->gradientInternalCoeffs();
}

template <typename T>
Foam::tmp<Foam::deviceField<T>>
Foam::deviceCoupledPatchField<T>::valueInternalCoeffs
(
    const tmp<deviceField<scalar>>& w
) const
{
    tmp<deviceField<T>> tfld
    (
        new deviceField<T>(this->size(), pTraits<T>::one)
    );
    for (label cmpt = 0; cmpt <pTraits<T>::nComponents; ++cmpt)
    {
        tmp<deviceField<scalar>> temp_1 = tfld.ref().component(cmpt);
        temp_1.ref() *= w.cref();
        tfld.ref().replace(cmpt, temp_1.ref());
    }
    return tfld;
}


template <typename T>
Foam::tmp<Foam::deviceField<T>>
Foam::deviceCoupledPatchField<T>::valueBoundaryCoeffs
(
    const tmp<deviceField<scalar>>& w
) const
{
    tmp<deviceField<T>> tfld
    (
        new deviceField<T>(this->size(), pTraits<T>::one)
    );
    for (label cmpt = 0; cmpt <pTraits<T>::nComponents; ++cmpt)
    {
        tmp<deviceField<scalar>> temp_1 = tfld.ref().component(cmpt);
        temp_1.ref() *= (temp_1.ref() - w.cref());
        tfld.ref().replace(cmpt, temp_1.ref());
    }
    return tfld;
}
// * * * * * * * * * * * * Private Member Functions  * * * * * * * * * * * * //

// * * * * * * * * * * * * * Non-member functions  * * * * * * * * * * * * * //


// * * * * * * * * * * * *  Explicit instantiations * * * * * * * * * * * *  //

template class Foam::deviceCoupledPatchField<Foam::scalar>;
template class Foam::deviceCoupledPatchField<Foam::vector>;
template class Foam::deviceCoupledPatchField<Foam::tensor>;

// ************************************************************************* //

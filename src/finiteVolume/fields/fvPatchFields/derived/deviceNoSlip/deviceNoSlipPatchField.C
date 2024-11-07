/*---------------------------------------------------------------------------*\
-------------------------------------------------------------------------------
    Copyright (C) 2023-2024 CINECA
    Copyright (C) 2016 OpenFOAM Foundation
    Copyright (C) 2017-2020 OpenCFD Ltd.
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

#include "deviceNoSlipPatchField.H"
#include "deviceMesh.H"
#include "deviceGeometricField.H"

namespace Foam
{

#define makeNoSlipFvPatchField(Type)                                            \
                                                                                \
typedef devicePatchField<Type> devicePatchField##Type;                          \
typedef deviceNoSlipPatchField<Type> deviceNoSlipPatchField##Type;              \
                                                                                \
defineTemplateTypeNameAndDebugWithName                                          \
(                                                                               \
    deviceNoSlipPatchField<Type>,                                               \
    "noSlip",                                                                   \
    0                                                                           \
);                                                                              \
                                                                                \
addToRunTimeSelectionTable                                                      \
(                                                                               \
    devicePatchField##Type,                                                     \
    deviceNoSlipPatchField##Type,                                               \
    word                                                                        \
);                                                                              \
                                                                                \
addToRunTimeSelectionTable                                                      \
(                                                                               \
    devicePatchField##Type,                                                     \
    deviceNoSlipPatchField##Type,                                               \
    word2                                                                       \
);                                                                              \
                                                                                \
addToRunTimeSelectionTable                                                      \
(                                                                               \
    devicePatchField##Type,                                                     \
    deviceNoSlipPatchField##Type,                                               \
    word3                                                                       \
);

makeNoSlipFvPatchField(scalar)
makeNoSlipFvPatchField(vector)
makeNoSlipFvPatchField(tensor)

}

// * * * * * * * * * * * * * * * Constructors  * * * * * * * * * * * * * * * //

// Construct a specific field boundary definition by explicitly passing all the needed data.
template <typename T>
Foam::deviceNoSlipPatchField<T>::deviceNoSlipPatchField
(
    const devicePatch&    boundaryMeshPatch,
    const deviceField<T>& internalField,
    const deviceMesh& mesh,
    const word&           type,
    const T* srcData
):
    Foam::deviceFixedValuePatchField<T>::deviceFixedValuePatchField
    (
        boundaryMeshPatch,
        internalField,
        mesh,
        type,
        srcData
    )
{
}

// Construct a specific field boundary definition by explicitly passing all the needed data.
template <typename T>
Foam::deviceNoSlipPatchField<T>::deviceNoSlipPatchField
(
    const devicePatch&    boundaryMeshPatch,
    const deviceField<T>& internalField,
    const deviceMesh& mesh,
    const word&           type,
    const dictionary&     dict,
    const T* srcData
):
    Foam::deviceFixedValuePatchField<T>::deviceFixedValuePatchField
    (
        boundaryMeshPatch,
        internalField,
        mesh,
        type,
	dict,
        srcData
    )
{
}

// Initialize a field boundary patch. This constructor assumes that the boundary condition does not need internal states.
template <typename T>
Foam::deviceNoSlipPatchField<T>::deviceNoSlipPatchField
(
        const devicePatch&    boundaryMeshPatch,
        const deviceField<T>& internalField,
        const deviceMesh& mesh,
        const word&           type,
        const  T               value
):
    Foam::deviceFixedValuePatchField<T>::deviceFixedValuePatchField
    (
        boundaryMeshPatch,
        internalField,
        mesh,
        type,
        value
    )
{
}

// Default destructor for the class
template <typename T>
Foam::deviceNoSlipPatchField<T>::~deviceNoSlipPatchField()
{
}

// * * * * * * * * * * * *  Public Member Functions * * * * * * * * * * * *  //

//- Return the matrix diagonal coefficients corresponding to the
//  evaluation of the value of this patchField with given weights
template <typename T>
Foam::tmp<Foam::deviceField<T>> Foam::deviceNoSlipPatchField<T>::valueInternalCoeffs
(
    const tmp<deviceField<scalar>>&
) const
{
    return tmp<deviceField<T>>
    (
        new deviceField<T>(this->size(), Zero)
    );
}

//- Return the matrix source coefficients corresponding to the
//  evaluation of the value of this patchField with given weights
template <typename T>
Foam::tmp<Foam::deviceField<T>> Foam::deviceNoSlipPatchField<T>::valueBoundaryCoeffs
(
    const tmp<deviceField<scalar>>&
) const
{
    return *this;
}

//- Return the matrix diagonal coefficients corresponding to the
//  evaluation of the gradient of this patchField
template <typename T>
Foam::tmp<Foam::deviceField<T>> Foam::deviceNoSlipPatchField<T>::gradientInternalCoeffs() const
{
    tmp<deviceField<T>> tfld
    (
        new deviceField<T>(this->size(), -pTraits<T>::one)
    );
    for (label cmpt = 0; cmpt < pTraits<T>::nComponents; ++cmpt)
    {
        tmp<deviceField<scalar>> temp_1 = tfld.ref().component(cmpt);
        temp_1.ref() *= this->mesh().deltaCoeffs().boundaryField()[this->patch().index()];
        tfld.ref().replace(cmpt, temp_1.ref());
    }
    return tfld;
};

//- Return the matrix diagonal coefficients corresponding to the
//  evaluation of the gradient of this patchField
template <typename T>
Foam::tmp<Foam::deviceField<T>> Foam::deviceNoSlipPatchField<T>::gradientBoundaryCoeffs() const
{
    tmp<deviceField<T>> tfld
    (
        new deviceField<T>(this->size(), Zero)
    );
    tfld.ref() = *this;
    for (label cmpt = 0; cmpt < pTraits<T>::nComponents; ++cmpt)
    {
        tmp<deviceField<scalar>> temp_1 = tfld.ref().component(cmpt);
        temp_1.ref() *= this->mesh().deltaCoeffs().boundaryField()[this->patch().index()];
        tfld.ref().replace(cmpt, temp_1.ref());
    }
    return tfld;
};

// * * * * * * * * * * * * Private Member Functions  * * * * * * * * * * * * //

// * * * * * * * * * * * * * Non-member functions  * * * * * * * * * * * * * //

// * * * * * * * * * * * *  Explicit instantiations * * * * * * * * * * * *  //

template class Foam::deviceNoSlipPatchField<Foam::scalar>;
template class Foam::deviceNoSlipPatchField<Foam::vector>;
template class Foam::deviceNoSlipPatchField<Foam::tensor>;

// ************************************************************************* //

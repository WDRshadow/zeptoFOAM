/*---------------------------------------------------------------------------*\
-------------------------------------------------------------------------------
    Copyright (C) 2023-2024 CINECA
    Copyright (C) 2011-2016 OpenFOAM Foundation
    Copyright (C) 2021 OpenCFD Ltd.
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

#include "deviceCalculatedPatchField.H"

namespace Foam
{

#define makeCalculatedFvPatchField(Type)                                        \
                                                                                \
typedef devicePatchField<Type> devicePatchField##Type;                          \
typedef deviceCalculatedPatchField<Type> deviceCalculatedPatchField##Type;      \
                                                                                \
defineTemplateTypeNameAndDebugWithName                                          \
(                                                                               \
    deviceCalculatedPatchField<Type>,                                           \
    "calculated",                                                               \
    0                                                                           \
);                                                                              \
                                                                                \
addToRunTimeSelectionTable                                                      \
(                                                                               \
    devicePatchField##Type,                                                     \
    deviceCalculatedPatchField##Type,                                           \
    word                                                                        \
);                                                                              \
                                                                                \
addToRunTimeSelectionTable                                                      \
(                                                                               \
    devicePatchField##Type,                                                     \
    deviceCalculatedPatchField##Type,                                           \
    word2                                                                       \
);                                                                              \
                                                                                \
addToRunTimeSelectionTable                                                      \
(                                                                               \
    devicePatchField##Type,                                                     \
    deviceCalculatedPatchField##Type,                                           \
    word3                                                                       \
);

makeCalculatedFvPatchField(scalar)
makeCalculatedFvPatchField(vector)
makeCalculatedFvPatchField(tensor)

}


// * * * * * * * * * * * * * * * Constructors  * * * * * * * * * * * * * * * //

// Construct a specific field boundary definition by explicitly
// passing all the needed data.
template <typename T>
Foam::deviceCalculatedPatchField<T>::deviceCalculatedPatchField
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
    )
{
}

// Construct a specific field boundary definition by explicitly
// passing all the needed data.
template <typename T>
Foam::deviceCalculatedPatchField<T>::deviceCalculatedPatchField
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
    )
{
}

// Initialize a field boundary patch. This constructor assumes that
// the boundary condition does not need internal states.
template <typename T>
Foam::deviceCalculatedPatchField<T>::deviceCalculatedPatchField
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
    )
{
}

// Default destructor for the class
template <typename T>
Foam::deviceCalculatedPatchField<T>::~deviceCalculatedPatchField()
{
}

// * * * * * * * * * * * *  Public Member Functions * * * * * * * * * * * *  //

//- Return the matrix diagonal coefficients corresponding to the
//  evaluation of the value of this patchField with given weights
template <typename T>
Foam::tmp<Foam::deviceField<T>> Foam::deviceCalculatedPatchField<T>::valueInternalCoeffs
(
    const tmp<deviceField<scalar>>&
) const
{
    FatalErrorInFunction
        << "cannot be called for a deviceCalculatedPatchField"
        << "\n    on patch " << this->patch().name()
        // << " of field " << this->internalField().name()
        << "\n    You are probably trying to solve for a field with a "
           "default boundary condition."
        << abort(FatalError);

    return *this;
}

//- Return the matrix source coefficients corresponding to the
//  evaluation of the value of this patchField with given weights
template <typename T>
Foam::tmp<Foam::deviceField<T>> Foam::deviceCalculatedPatchField<T>::valueBoundaryCoeffs
(
    const tmp<deviceField<scalar>>&
) const
{
    FatalErrorInFunction
        << "cannot be called for a deviceCalculatedPatchField"
        << "\n    on patch " << this->patch().name()
        // << " of field " << this->internalField().name()
        << "\n    You are probably trying to solve for a field with a "
           "default boundary condition."
        << abort(FatalError);

    return *this;
}

// * * * * * * * * * * * * Private Member Functions  * * * * * * * * * * * * //

// * * * * * * * * * * * * * Non-member functions  * * * * * * * * * * * * * //

// * * * * * * * * * * * *  Explicit instantiations * * * * * * * * * * * *  //

template class Foam::deviceCalculatedPatchField<Foam::scalar>;
template class Foam::deviceCalculatedPatchField<Foam::vector>;
template class Foam::deviceCalculatedPatchField<Foam::tensor>;

// ************************************************************************* //

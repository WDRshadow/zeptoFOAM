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

#include "deviceSlipPatchField.H"
#include "deviceMesh.H"
#include "deviceGeometricField.H"

namespace Foam
{

#define makeSlipFvPatchField(Type)                                              \
                                                                                \
typedef devicePatchField<Type> devicePatchField##Type;                          \
typedef deviceSlipPatchField<Type> deviceSlipPatchField##Type;                  \
                                                                                \
defineTemplateTypeNameAndDebugWithName                                          \
(                                                                               \
    deviceSlipPatchField<Type>,                                                 \
    "slip",                                                                     \
    0                                                                           \
);                                                                              \
                                                                                \
addToRunTimeSelectionTable                                                      \
(                                                                               \
    devicePatchField##Type,                                                     \
    deviceSlipPatchField##Type,                                                 \
    word                                                                        \
);                                                                              \
                                                                                \
addToRunTimeSelectionTable                                                      \
(                                                                               \
    devicePatchField##Type,                                                     \
    deviceSlipPatchField##Type,                                                 \
    word2                                                                       \
);                                                                              \
                                                                                \
addToRunTimeSelectionTable                                                      \
(                                                                               \
    devicePatchField##Type,                                                     \
    deviceSlipPatchField##Type,                                                 \
    word3                                                                       \
);

makeSlipFvPatchField(scalar)
makeSlipFvPatchField(vector)
makeSlipFvPatchField(tensor)

}

// * * * * * * * * * * * * * * * Constructors  * * * * * * * * * * * * * * * //

// Construct a specific field boundary definition by explicitly passing all the needed data.
template <typename T>
Foam::deviceSlipPatchField<T>::deviceSlipPatchField
(
    const devicePatch&    boundaryMeshPatch,
    const deviceField<T>& internalField,
    const deviceMesh& mesh,
    const word&           type,
    const T* srcData
):
    Foam::deviceBasicSymmetryPatchField<T>::deviceBasicSymmetryPatchField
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
Foam::deviceSlipPatchField<T>::deviceSlipPatchField
(
    const devicePatch&    boundaryMeshPatch,
    const deviceField<T>& internalField,
    const deviceMesh& mesh,
    const word&           type,
    const dictionary&     dict,
    const T* srcData
):
    Foam::deviceBasicSymmetryPatchField<T>::deviceBasicSymmetryPatchField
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
Foam::deviceSlipPatchField<T>::deviceSlipPatchField
(
        const devicePatch&    boundaryMeshPatch,
        const deviceField<T>& internalField,
        const deviceMesh& mesh,
        const word&           type,
        const  T               value
):
    Foam::deviceBasicSymmetryPatchField<T>::deviceBasicSymmetryPatchField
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
Foam::deviceSlipPatchField<T>::~deviceSlipPatchField()
{
}

// * * * * * * * * * * * *  Public Member Functions * * * * * * * * * * * *  //

// * * * * * * * * * * * * Private Member Functions  * * * * * * * * * * * * //

// * * * * * * * * * * * * * Non-member functions  * * * * * * * * * * * * * //

// * * * * * * * * * * * *  Explicit instantiations * * * * * * * * * * * *  //

template class Foam::deviceSlipPatchField<Foam::scalar>;
template class Foam::deviceSlipPatchField<Foam::vector>;
template class Foam::deviceSlipPatchField<Foam::tensor>;

// ************************************************************************* //

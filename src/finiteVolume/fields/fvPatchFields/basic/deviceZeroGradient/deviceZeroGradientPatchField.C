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

#include "deviceZeroGradientPatchField.H"
#include "deviceMesh.H"

namespace Foam
{

#define makeZeroGradientFvPatchField(Type)                                      \
                                                                                \
typedef devicePatchField<Type> devicePatchField##Type;                          \
typedef deviceZeroGradientPatchField<Type> deviceZeroGradientPatchField##Type;  \
                                                                                \
defineTemplateTypeNameAndDebugWithName                                          \
(                                                                               \
    deviceZeroGradientPatchField<Type>,                                         \
    "zeroGradient",                                                             \
    0                                                                           \
);                                                                              \
                                                                                \
addToRunTimeSelectionTable                                                      \
(                                                                               \
    devicePatchField##Type,                                                     \
    deviceZeroGradientPatchField##Type,                                         \
    word                                                                        \
);                                                                              \
                                                                                \
addToRunTimeSelectionTable                                                      \
(                                                                               \
    devicePatchField##Type,                                                     \
    deviceZeroGradientPatchField##Type,                                         \
    word2                                                                       \
);                                                                              \
                                                                                \
addToRunTimeSelectionTable                                                      \
(                                                                               \
    devicePatchField##Type,                                                     \
    deviceZeroGradientPatchField##Type,                                         \
    word3                                                                       \
);

makeZeroGradientFvPatchField(scalar)
makeZeroGradientFvPatchField(vector)
makeZeroGradientFvPatchField(tensor)

}


// * * * * * * * * * * * * * * * Constructors  * * * * * * * * * * * * * * * //

// Construct a specific field boundary definition by explicitly passing all the needed data.
template <typename T>
Foam::deviceZeroGradientPatchField<T>::deviceZeroGradientPatchField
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

// Construct a specific field boundary definition by explicitly passing all the needed data.
template <typename T>
Foam::deviceZeroGradientPatchField<T>::deviceZeroGradientPatchField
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
Foam::deviceZeroGradientPatchField<T>::deviceZeroGradientPatchField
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
Foam::deviceZeroGradientPatchField<T>::~deviceZeroGradientPatchField()
{
}

// * * * * * * * * * * * *  Public Member Functions * * * * * * * * * * * *  //

//- Return the matrix diagonal coefficients corresponding to the
//  evaluation of the value of this patchField with given weights
template <typename T>
Foam::tmp<Foam::deviceField<T>> Foam::deviceZeroGradientPatchField<T>::valueInternalCoeffs
(
    const tmp<deviceField<scalar>>&
) const
{
    return tmp<deviceField<T>>
    (
        new deviceField<T>(this->size(), pTraits<T>::one)
    );
}

//- Return the matrix source coefficients corresponding to the
//  evaluation of the value of this patchField with given weights
template <typename T>
Foam::tmp<Foam::deviceField<T>> Foam::deviceZeroGradientPatchField<T>::valueBoundaryCoeffs
(
    const tmp<deviceField<scalar>>&
) const
{
    return tmp<deviceField<T>>
    (
        new deviceField<T>(this->size(), Zero)
    );
}

//- Evaluate the patch field, sets updated() to false
template <typename T>
void Foam::deviceZeroGradientPatchField<T>::evaluate
(
    const Pstream::commsTypes commsType
)
{
    if (!this->updated())
    {
        this->updateCoeffs();
    }
    devicePatchField<T>::extrapolateInternal();  // Zero-gradient patch values
    devicePatchField<T>::evaluate();
    return;
}

// * * * * * * * * * * * * Private Member Functions  * * * * * * * * * * * * //

// * * * * * * * * * * * * * Non-member functions  * * * * * * * * * * * * * //

// * * * * * * * * * * * *  Explicit instantiations * * * * * * * * * * * *  //

template class Foam::deviceZeroGradientPatchField<Foam::scalar>;
template class Foam::deviceZeroGradientPatchField<Foam::vector>;
template class Foam::deviceZeroGradientPatchField<Foam::tensor>;

// ************************************************************************* //

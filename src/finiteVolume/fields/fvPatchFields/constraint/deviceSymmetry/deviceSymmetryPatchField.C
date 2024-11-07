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

#include "deviceSymmetryPatchField.H"

namespace Foam
{

#define makeSymmetryFvPatchField(Type)                                                   \
                                                                                         \
typedef devicePatchField<Type> devicePatchField##Type;                                   \
typedef deviceSymmetryPatchField<Type> deviceSymmetryPatchField##Type;                   \
                                                                                         \
defineTemplateTypeNameAndDebugWithName(deviceSymmetryPatchField<Type>, "symmetry", 0);   \
                                                                                         \
addToRunTimeSelectionTable                                                               \
(                                                                                        \
    devicePatchField##Type,                                                              \
    deviceSymmetryPatchField##Type,                                                      \
    word                                                                                 \
);                                                                                       \
                                                                                         \
addToRunTimeSelectionTable                                                               \
(                                                                                        \
    devicePatchField##Type,                                                              \
    deviceSymmetryPatchField##Type,                                                      \
    word2                                                                                \
);                                                                                       \
                                                                                         \
addToRunTimeSelectionTable                                                               \
(                                                                                        \
    devicePatchField##Type,                                                              \
    deviceSymmetryPatchField##Type,                                                      \
    word3                                                                                \
);

makeSymmetryFvPatchField(scalar)
makeSymmetryFvPatchField(vector)
makeSymmetryFvPatchField(tensor)

}

// * * * * * * * * * * * * * * * * Constructors  * * * * * * * * * * * * * * //

template<class Type>
Foam::deviceSymmetryPatchField<Type>::deviceSymmetryPatchField
(
    const devicePatch& boundaryMeshPatch,
    const deviceField<Type>& internalField,
    const deviceMesh& mesh,
    const word& type,
    const Type* srcData
):
    deviceBasicSymmetryPatchField<Type>
    (
        boundaryMeshPatch,
        internalField,
        mesh,
        type,
        srcData
    )
{}

template<class Type>
Foam::deviceSymmetryPatchField<Type>::deviceSymmetryPatchField
(
    const devicePatch& boundaryMeshPatch,
    const deviceField<Type>& internalField,
    const deviceMesh& mesh,
    const word& type,
    const dictionary& dict,
    const Type* srcData
):
    deviceBasicSymmetryPatchField<Type>
    (
        boundaryMeshPatch,
        internalField,
        mesh,
        type,
	dict,
        srcData
    )
{}

template<class Type>
Foam::deviceSymmetryPatchField<Type>::deviceSymmetryPatchField
(
    const devicePatch& boundaryMeshPatch,
    const deviceField<Type>& internalField,
    const deviceMesh& mesh,
    const word& type,
    const Type value
):
    deviceBasicSymmetryPatchField<Type>
    (
        boundaryMeshPatch,
        internalField,
        mesh,
        type,
        value
    )
{}


/* template<class Type>
Foam::deviceSymmetryPatchField<Type>::deviceSymmetryPatchField
(
    const deviceSymmetryPatchField<Type>& ptf,
    const fvPatch& p,
    const DimensionedField<Type, volMesh>& iF,
    const fvPatchFieldMapper& mapper
):
    deviceBasicSymmetryPatchField<Type>(ptf, p, iF, mapper)
{
    if (!isType<symmetryFvPatch>(this->patch()))
    {
        FatalErrorInFunction
            << "\n    patch type '" << p.type()
            << "' not constraint type '" << typeName << "'"
            << "\n    for patch " << p.name()
            << " of field " << this->internalField().name()
            << " in file " << this->internalField().objectPath()
            << exit(FatalError);
    }
} */


template<class Type>
Foam::deviceSymmetryPatchField<Type>::deviceSymmetryPatchField
(
    const deviceSymmetryPatchField<Type>& ptf
)
:
    deviceBasicSymmetryPatchField<Type>(ptf)
{}


/* template<class Type>
Foam::deviceSymmetryPatchField<Type>::deviceSymmetryPatchField
(
    const deviceSymmetryPatchField<Type>& ptf,
    const DimensionedField<Type, volMesh>& iF
)
:
    deviceBasicSymmetryPatchField<Type>(ptf, iF)
{} */

// * * * * * * * * * * * *  Explicit instantiations * * * * * * * * * * * *  //

template class Foam::deviceSymmetryPatchField<Foam::scalar>;
template class Foam::deviceSymmetryPatchField<Foam::vector>;
template class Foam::deviceSymmetryPatchField<Foam::tensor>;

// ************************************************************************* //

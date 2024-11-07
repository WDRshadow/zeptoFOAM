/*---------------------------------------------------------------------------*\
-------------------------------------------------------------------------------
    Copyright (C) 2023-2024 CINECA
    Copyright (C) 2011-2017 OpenFOAM Foundation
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

#include "deviceInletOutletPatchField.H"
#include "deviceGeometricField.H"

namespace Foam
{

#define makeInletOutletFvPatchField(Type)                                       \
                                                                                \
typedef devicePatchField<Type> devicePatchField##Type;                          \
typedef deviceInletOutletPatchField<Type> deviceInletOutletPatchField##Type;    \
                                                                                \
defineTemplateTypeNameAndDebugWithName                                          \
(                                                                               \
    deviceInletOutletPatchField<Type>,                                          \
    "inletOutlet",                                                              \
    0                                                                           \
);                                                                              \
                                                                                \
addToRunTimeSelectionTable                                                      \
(                                                                               \
    devicePatchField##Type,                                                     \
    deviceInletOutletPatchField##Type,                                          \
    word                                                                        \
);                                                                              \
                                                                                \
addToRunTimeSelectionTable                                                      \
(                                                                               \
    devicePatchField##Type,                                                     \
    deviceInletOutletPatchField##Type,                                          \
    word2                                                                       \
);                                                                              \
                                                                                \
addToRunTimeSelectionTable                                                      \
(                                                                               \
    devicePatchField##Type,                                                     \
    deviceInletOutletPatchField##Type,                                          \
    word3                                                                       \
);

makeInletOutletFvPatchField(scalar)
makeInletOutletFvPatchField(vector)
makeInletOutletFvPatchField(tensor)

}

// * * * * * * * * * * * * * * * * Constructors  * * * * * * * * * * * * * * //

template<class Type>
Foam::deviceInletOutletPatchField<Type>::deviceInletOutletPatchField
(
    const devicePatch& boundaryMeshPatch,
    const deviceField<Type>& internalField,
    const deviceMesh& mesh,
    const word& type,
    const Type* srcData
)
:
    Foam::deviceMixedPatchField<Type>::deviceMixedPatchField
    (
        boundaryMeshPatch,
        internalField,
        mesh,
        type,
        srcData
    ),
    phiPtr_(nullptr)
{
    this->refValue() = Zero;
    this->refGrad() = Zero;
    this->valueFraction() = 0.0;
}

template<class Type>
Foam::deviceInletOutletPatchField<Type>::deviceInletOutletPatchField
(
    const devicePatch& boundaryMeshPatch,
    const deviceField<Type>& internalField,
    const deviceMesh& mesh,
    const word& type,
    const dictionary& dict,
    const Type* srcData
)
:
    Foam::deviceMixedPatchField<Type>::deviceMixedPatchField
    (
        boundaryMeshPatch,
        internalField,
        mesh,
        type,
	dict,
        srcData
    ),
    phiPtr_(nullptr)
{
    const entry* e = dict.findEntry("inletValue");
    this->refValue().assign(*e, this->size());
    this->refGrad() = Zero;
    this->valueFraction() = 0.0;
}

template<class Type>
Foam::deviceInletOutletPatchField<Type>::deviceInletOutletPatchField
(
    const devicePatch& boundaryMeshPatch,
    const deviceField<Type>& internalField,
    const deviceMesh& mesh,
    const word& type,
    Type value
)
:
    Foam::deviceMixedPatchField<Type>::deviceMixedPatchField
    (
        boundaryMeshPatch,
        internalField,
        mesh,
        type,
        value
    ),
    phiPtr_(nullptr)
{
    this->refValue() = Zero;
    this->refGrad() = Zero;
    this->valueFraction() = 0.0;
}


template<class Type>
Foam::deviceInletOutletPatchField<Type>::deviceInletOutletPatchField
(
    const deviceInletOutletPatchField<Type>& ptf
)
:
    deviceMixedPatchField<Type>(ptf),
    phiPtr_(ptf.phiPtr_)
{}


/* template<class Type>
Foam::deviceInletOutletPatchField<Type>::deviceInletOutletPatchField
(
    const deviceInletOutletPatchField<Type>& ptf,
    const fvPatch& p,
    const deviceField<Type>& iF,
    const fvPatchFieldMapper& mapper
)
:
    deviceMixedPatchField<Type>(ptf, p, iF, mapper),
    phiPtr_(ptf.phiPtr_)
{}


template<class Type>
Foam::deviceInletOutletPatchField<Type>::deviceInletOutletPatchField
(
    const fvPatch& p,
    const deviceField<Type>& iF,
    const dictionary& dict
)
:
    deviceMixedPatchField<Type>(p, iF),
    phiName_(dict.getOrDefault<word>("phi", "phi"))
{
    fvPatchFieldBase::readDict(dict);

    // Require inletValue (MUST_READ)
    this->refValue().assign("inletValue", dict, p.size());
    this->refGrad() = Zero;
    this->valueFraction() = 0;

    if (!this->readValueEntry(dict))
    {
        devicePatchField<Type>::extrapolateInternal();
    }
}


template<class Type>
Foam::deviceInletOutletPatchField<Type>::deviceInletOutletPatchField
(
    const deviceInletOutletPatchField<Type>& ptf,
    const deviceField<Type>& iF
)
:
    deviceMixedPatchField<Type>(ptf, iF),
    phiPtr_(ptf.phiPtr_)
{} */


// * * * * * * * * * * * * * * * Member Functions  * * * * * * * * * * * * * //

template<class Type>
void Foam::deviceInletOutletPatchField<Type>::updateCoeffs()
{
    if (this->updated())
    {
        return;
    }

    if (phiPtr_)
    {
        const tmp<deviceField<scalar>> phipTmp = phiPtr_->boundaryField()[this->patch().index()].component(0);
        const deviceField<scalar>& phip = phipTmp();
        this->valueFraction() = neg(phip);
    }

    deviceMixedPatchField<Type>::updateCoeffs();
}


/* template<class Type>
void Foam::deviceInletOutletPatchField<Type>::write(Ostream& os) const
{
    devicePatchField<Type>::write(os);
    os.writeEntryIfDifferent<word>("phi", "phi", phiName_);
    this->refValue().writeEntry("inletValue", os);
    devicePatchField<Type>::writeValueEntry(os);
} */


// * * * * * * * * * * * * * * * Member Operators  * * * * * * * * * * * * * //

/* template<class Type>
void Foam::deviceInletOutletPatchField<Type>::operator=
(
    const devicePatchField<Type>& ptf
)
{
    devicePatchField<Type>::operator=
    (
        this->valueFraction()*this->refValue()
        + (1 - this->valueFraction())*ptf
    );
} */

// * * * * * * * * * * * *  Explicit instantiations * * * * * * * * * * * *  //

template class Foam::deviceInletOutletPatchField<Foam::scalar>;
template class Foam::deviceInletOutletPatchField<Foam::vector>;
template class Foam::deviceInletOutletPatchField<Foam::tensor>;

// ************************************************************************* //

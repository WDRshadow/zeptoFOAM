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

#include "deviceMixedPatchField.H"
#include "deviceMesh.H"
#include "deviceGeometricField.H"

// * * * * * * * * * * * * Protected Member Functions  * * * * * * * * * * * //

template<class Type>
bool Foam::deviceMixedPatchField<Type>::readMixedEntries
(
    const dictionary& dict,
    IOobjectOption::readOption readOpt
)
{
    if (!IOobjectOption::isAnyRead(readOpt)) return false;
    const auto& p = this->patch();


    // If there is a 'refValue', also require all others
    const auto* hasValue = dict.findEntry("refValue", keyType::LITERAL);

    if (!hasValue && IOobjectOption::isReadOptional(readOpt))
    {
        return false;
    }

    const auto* hasGrad = dict.findEntry("refGradient", keyType::LITERAL);
    const auto* hasFrac = dict.findEntry("valueFraction", keyType::LITERAL);

    // Combined error message on failure
    if (!hasValue || !hasGrad || !hasFrac)
    {
        FatalIOErrorInFunction(dict)
            << "Required entries:";

        if (!hasValue) FatalIOError << " 'refValue'";
        if (!hasGrad)  FatalIOError << " 'refGradient'";
        if (!hasFrac)  FatalIOError << " 'valueFraction'";

        FatalIOError
            << " : missing for patch " << p.name()
            << " : in dictionary " << dict.relativeName() << nl
            << exit(FatalIOError);
    }

    // Everything verified - can assign
    refValue_.assign(*hasValue, p.size());
    refGrad_.assign(*hasGrad, p.size());
    valueFraction_.assign(*hasFrac, p.size());

    return true;
}


// * * * * * * * * * * * * * * * * Constructors  * * * * * * * * * * * * * * //

template<class Type>
Foam::deviceMixedPatchField<Type>::deviceMixedPatchField
(
    const devicePatch& boundaryMeshPatch,
    const deviceField<Type>& internalField,
    const deviceMesh& mesh,
    const word& type,
    const Type* srcData
)
:
    Foam::devicePatchField<Type>::devicePatchField
    (
        boundaryMeshPatch,
        internalField,
        mesh,
        type,
        srcData
    ),
    refValue_(boundaryMeshPatch.size()),
    refGrad_(boundaryMeshPatch.size()),
    valueFraction_(boundaryMeshPatch.size()),
    source_(boundaryMeshPatch.size(), Zero)
{}

template<class Type>
Foam::deviceMixedPatchField<Type>::deviceMixedPatchField
(
    const devicePatch& boundaryMeshPatch,
    const deviceField<Type>& internalField,
    const deviceMesh& mesh,
    const word& type,
    const dictionary& dict,
    const Type* srcData
)
:
    Foam::devicePatchField<Type>::devicePatchField
    (
        boundaryMeshPatch,
        internalField,
        mesh,
        type,
	dict,
        srcData
    ),
    refValue_(boundaryMeshPatch.size()),
    refGrad_(boundaryMeshPatch.size()),
    valueFraction_(boundaryMeshPatch.size()),
    source_(boundaryMeshPatch.size(), Zero)
{}

template<class Type>
Foam::deviceMixedPatchField<Type>::deviceMixedPatchField
(
    const devicePatch& boundaryMeshPatch,
    const deviceField<Type>& internalField,
    const deviceMesh& mesh,
    const word& type,
    const Type value
)
:
    Foam::devicePatchField<Type>::devicePatchField
    (
        boundaryMeshPatch,
        internalField,
        mesh,
        type,
        value
    ),
    refValue_(boundaryMeshPatch.size(), Zero),
    refGrad_(boundaryMeshPatch.size(), Zero),
    valueFraction_(boundaryMeshPatch.size(), Zero),
    source_(boundaryMeshPatch.size(), Zero)
{}


template<class Type>
Foam::deviceMixedPatchField<Type>::deviceMixedPatchField
(
    const deviceMixedPatchField<Type>& ptf
)
:
    Foam::devicePatchField<Type>::devicePatchField(ptf),
    refValue_(ptf.refValue_),
    refGrad_(ptf.refGrad_),
    valueFraction_(ptf.valueFraction_),
    source_(ptf.source_)
{}


/* template<class Type>
Foam::deviceMixedPatchField<Type>::deviceMixedPatchField
(
    const devicePatch& p,
    const deviceField<Type>& iF,
    const dictionary& dict,
    IOobjectOption::readOption requireMixed
)
:
    // The "value" entry is not required
    devicePatchField<Type>(p, iF, dict, IOobjectOption::NO_READ),
    refValue_(p.size()),
    refGrad_(p.size()),
    valueFraction_(p.size()),
    source_(p.size(), Zero)
{
    if (!readMixedEntries(dict, requireMixed))
    {
        // Not read (eg, optional and missing): no evaluate possible/need
        return;
    }

    // Could also check/clamp fraction to 0-1 range
    evaluate();
}

template<class Type>
Foam::deviceMixedPatchField<Type>::deviceMixedPatchField
(
    const deviceMixedPatchField<Type>& ptf,
    const devicePatch& p,
    const deviceField<Type>& iF,
    const fvPatchFieldMapper& mapper
)
:
    devicePatchField<Type>(ptf, p, iF, mapper),
    refValue_(ptf.refValue_, mapper),
    refGrad_(ptf.refGrad_, mapper),
    valueFraction_(ptf.valueFraction_, mapper),
    source_(ptf.source_, mapper)
{
    if (notNull(iF) && mapper.hasUnmapped())
    {
        WarningInFunction
            << "On field " << iF.name() << " patch " << p.name()
            << " patchField " << this->type()
            << " : mapper does not map all values." << nl
            << "    To avoid this warning fully specify the mapping in derived"
            << " patch fields." << endl;
    }
} */

/* template<class Type>
Foam::deviceMixedPatchField<Type>::deviceMixedPatchField
(
    const deviceMixedPatchField<Type>& ptf,
    const deviceField<Type>& iF
)
:
    devicePatchField<Type>(ptf, iF),
    refValue_(ptf.refValue_),
    refGrad_(ptf.refGrad_),
    valueFraction_(ptf.valueFraction_),
    source_(ptf.source_)
{} */


// * * * * * * * * * * * * * * * Member Functions  * * * * * * * * * * * * * //

/* template<class Type>
void Foam::deviceMixedPatchField<Type>::autoMap
(
    const fvPatchFieldMapper& m
)
{
    devicePatchField<Type>::autoMap(m);
    refValue_.autoMap(m);
    refGrad_.autoMap(m);
    valueFraction_.autoMap(m);
    source_.autoMap(m);
}


template<class Type>
void Foam::deviceMixedPatchField<Type>::rmap
(
    const devicePatchField<Type>& ptf,
    const labelList& addr
)
{
    devicePatchField<Type>::rmap(ptf, addr);

    const deviceMixedPatchField<Type>& mptf =
        refCast<const deviceMixedPatchField<Type>>(ptf);

    refValue_.rmap(mptf.refValue_, addr);
    refGrad_.rmap(mptf.refGrad_, addr);
    valueFraction_.rmap(mptf.valueFraction_, addr);
    source_.rmap(mptf.source_, addr);
} */


template<class Type>
void Foam::deviceMixedPatchField<Type>::evaluate(const Pstream::commsTypes)
{
    if (!this->updated())
    {
        this->updateCoeffs();
    }

    deviceField<Type>::operator=
    (
        lerp
        (
            (this->patchInternalField()() + (refGrad_/this->mesh().deltaCoeffs().boundaryField()[this->patch().index()])())(),
            refValue_,
            valueFraction_
        )
    );

    devicePatchField<Type>::evaluate();
}


template<class Type>
Foam::tmp<Foam::deviceField<Type>>
Foam::deviceMixedPatchField<Type>::snGrad() const
{
    return lerp
    (
        refGrad_,
        ((refValue_ - this->patchInternalField()())()*this->mesh().deltaCoeffs().boundaryField()[this->patch().index()])(),
        valueFraction_
    );
}


template<class Type>
Foam::tmp<Foam::deviceField<Type>>
Foam::deviceMixedPatchField<Type>::valueInternalCoeffs
(
    const tmp<deviceField<scalar>>&
) const
{
    tmp<deviceField<Type>> tfld
    (
        new deviceField<Type>(this->size(), pTraits<Type>::one)
    );
    tmp<deviceField<scalar>> tone // WIP: this can be avoided by implementing a "deviceField<Type> - Type" operator
    (
        new deviceField<scalar>(this->size(), pTraits<scalar>::one)
    );
    tfld.ref()*=(tone() - valueFraction_);
    return tfld;
}


template<class Type>
Foam::tmp<Foam::deviceField<Type>>
Foam::deviceMixedPatchField<Type>::valueBoundaryCoeffs
(
    const tmp<deviceField<scalar>>&
) const
{
    const tmp<deviceField<Type>> refGradValue = refGrad_/this->mesh().deltaCoeffs().boundaryField()[this->patch().index()];
    return lerp
    (
        refGradValue(),
        refValue_,
        valueFraction_
    );
}


template<class Type>
Foam::tmp<Foam::deviceField<Type>>
Foam::deviceMixedPatchField<Type>::gradientInternalCoeffs() const
{
    tmp<deviceField<Type>> tfld
    (
        new deviceField<Type>(this->size(), -pTraits<Type>::one)
    );
    tfld.ref()*=(valueFraction_*this->mesh().deltaCoeffs().boundaryField()[this->patch().index()]);
    return tfld;
}


template<class Type>
Foam::tmp<Foam::deviceField<Type>>
Foam::deviceMixedPatchField<Type>::gradientBoundaryCoeffs() const
{
    const tmp<deviceField<Type>> refValueGrad = refValue_*this->mesh().deltaCoeffs().boundaryField()[this->patch().index()];
    return lerp
    (
        refGrad_,
        refValueGrad(),
        valueFraction_
    );
}

/* template<class Type>
void Foam::deviceMixedPatchField<Type>::write(Ostream& os) const
{
    devicePatchField<Type>::write(os);
    refValue_.writeEntry("refValue", os);
    refGrad_.writeEntry("refGradient", os);
    valueFraction_.writeEntry("valueFraction", os);
    source_.writeEntry("source", os);
    devicePatchField<Type>::writeValueEntry(os);
} */

// * * * * * * * * * * * *  Explicit instantiations * * * * * * * * * * * *  //

template class Foam::deviceMixedPatchField<Foam::scalar>;
template class Foam::deviceMixedPatchField<Foam::vector>;
template class Foam::deviceMixedPatchField<Foam::tensor>;

// ************************************************************************* //

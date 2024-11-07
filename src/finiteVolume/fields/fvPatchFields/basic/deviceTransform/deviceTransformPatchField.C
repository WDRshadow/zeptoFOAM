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

#include "deviceTransformPatchField.H"
#include "deviceMesh.H"
#include "deviceGeometricField.H"

// * * * * * * * * * * * * * * * Member Functions  * * * * * * * * * * * * * //


template<class Type>
Foam::deviceTransformPatchField<Type>::deviceTransformPatchField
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
    )
{}

template<class Type>
Foam::deviceTransformPatchField<Type>::deviceTransformPatchField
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
    )
{}

template<class Type>
Foam::deviceTransformPatchField<Type>::deviceTransformPatchField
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
    )
{}


template<class Type>
Foam::deviceTransformPatchField<Type>::deviceTransformPatchField
(
    const deviceTransformPatchField<Type>& ptf
)
:
    devicePatchField<Type>(ptf)
{}


/* template<class Type>
Foam::deviceTransformPatchField<Type>::deviceTransformPatchField
(
    const deviceTransformPatchField<Type>& ptf,
    const DimensionedField<Type, volMesh>& iF
)
:
    devicePatchField<Type>(ptf, iF)
{} */


// * * * * * * * * * * * * * * * Member Functions  * * * * * * * * * * * * * //

template<class Type>
Foam::tmp<Foam::deviceField<Type>>
Foam::deviceTransformPatchField<Type>::valueInternalCoeffs
(
    const tmp<deviceField<scalar>>&
) const
{
    tmp<deviceField<Type>> tres = tmp<deviceField<Type>>::New(this->size(), pTraits<Type>::one);
    deviceField<Type>& res = tres.ref();
    tmp<deviceField<Type>> tsnGradTD(snGradTransformDiag());
    const deviceField<Type>& snGradTD = tsnGradTD.cref();
    res -= snGradTD;
    return tres;
}


template<class Type>
Foam::tmp<Foam::deviceField<Type>>
Foam::deviceTransformPatchField<Type>::valueBoundaryCoeffs
(
    const tmp<deviceField<scalar>>&
) const
{
    const tmp<deviceField<scalar>> tweights(this->mesh().weights().boundaryField()[this->patch().index()]);
    const deviceField<scalar>& weights = tweights.cref();
    const tmp<deviceField<Type>> tvalIntCoeffs(valueInternalCoeffs(weights));
    const deviceField<Type>& valIntCoeffs = tvalIntCoeffs.cref();
    const tmp<deviceField<Type>> tpatchIntField(this->patchInternalField());
    const deviceField<Type>& patchIntField = tpatchIntField.cref();
    const tmp<deviceField<Type>> tprod(cmptMultiply(valIntCoeffs, patchIntField));
    const deviceField<Type>& prod = tprod.ref();
    tmp<deviceField<Type>> tres = tmp<deviceField<Type>>::New(*this);
    deviceField<Type>& res = tres.ref();
    res -= prod;
    return tres;
}


template<class Type>
Foam::tmp<Foam::deviceField<Type>>
Foam::deviceTransformPatchField<Type>::gradientInternalCoeffs() const
{
    tmp<deviceField<scalar>> tdeltaCoeffs = tmp<deviceField<scalar>>::New(this->mesh().deltaCoeffs().boundaryField()[this->patch().index()]);
    deviceField<scalar>& deltaCoeffs = tdeltaCoeffs.ref();
    deltaCoeffs *= -1.0;
    tmp<deviceField<Type>> tsnGradTD(snGradTransformDiag());
    const deviceField<Type>& snGradTD = tsnGradTD.cref();
    tmp<deviceField<Type>> tres = snGradTD*deltaCoeffs;
    return tres;
}


template<class Type>
Foam::tmp<Foam::deviceField<Type>>
Foam::deviceTransformPatchField<Type>::gradientBoundaryCoeffs() const
{
    const tmp<deviceField<Type>> tgradIntCoeffs(gradientInternalCoeffs());
    const deviceField<Type>& gradIntCoeffs = tgradIntCoeffs.cref();
    const tmp<deviceField<Type>> tpatchIntField(this->patchInternalField());
    const deviceField<Type>& patchIntField = tpatchIntField.cref();
    const tmp<deviceField<Type>> tprod(cmptMultiply(gradIntCoeffs, patchIntField));
    const deviceField<Type>& prod = tprod.ref();
    tmp<deviceField<Type>> tres(this->snGrad());
    deviceField<Type>& res = tres.ref();
    res -= prod;
    return tres;
}


// * * * * * * * * * * * * * * * Member Operators  * * * * * * * * * * * * * //

template<class Type>
void Foam::deviceTransformPatchField<Type>::operator=
(
    const devicePatchField<Type>& ptf
)
{
    this->evaluate();
}

// * * * * * * * * * * * *  Explicit instantiations * * * * * * * * * * * *  //

template class Foam::deviceTransformPatchField<Foam::scalar>;
template class Foam::deviceTransformPatchField<Foam::vector>;
template class Foam::deviceTransformPatchField<Foam::tensor>;

template<>
Foam::tmp<Foam::deviceField<Foam::scalar>>
Foam::deviceTransformPatchField<Foam::scalar>::valueInternalCoeffs
(
    const tmp<deviceField<scalar>>&
) const
{
    return tmp<deviceField<scalar>>::New(this->size(), 1.0);
}


template<>
Foam::tmp<Foam::deviceField<Foam::scalar>>
Foam::deviceTransformPatchField<Foam::scalar>::gradientInternalCoeffs() const
{
    return tmp<deviceField<scalar>>::New(this->size(), Zero);
}


// ************************************************************************* //

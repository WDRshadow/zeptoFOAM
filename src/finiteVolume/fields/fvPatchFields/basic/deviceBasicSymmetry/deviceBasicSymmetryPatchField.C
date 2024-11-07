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

#include "deviceBasicSymmetryPatchField.H"
#include "deviceMesh.H"
#include "deviceGeometricField.H"
#include "deviceTransform.H"
// #include "symmTransformField.H"


// * * * * * * * * * * * * * * * * Constructors  * * * * * * * * * * * * * * //

template<class Type>
Foam::deviceBasicSymmetryPatchField<Type>::deviceBasicSymmetryPatchField
(
    const devicePatch& boundaryMeshPatch,
    const deviceField<Type>& internalField,
    const deviceMesh& mesh,
    const word& type,
    const Type* srcData
)
:
    Foam::deviceTransformPatchField<Type>::deviceTransformPatchField
    (
        boundaryMeshPatch,
        internalField,
        mesh,
        type,
        srcData
    )
{}

template<class Type>
Foam::deviceBasicSymmetryPatchField<Type>::deviceBasicSymmetryPatchField
(
    const devicePatch& boundaryMeshPatch,
    const deviceField<Type>& internalField,
    const deviceMesh& mesh,
    const word& type,
    const dictionary& dict,
    const Type* srcData
)
:
    Foam::deviceTransformPatchField<Type>::deviceTransformPatchField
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
Foam::deviceBasicSymmetryPatchField<Type>::deviceBasicSymmetryPatchField
(
    const devicePatch& boundaryMeshPatch,
    const deviceField<Type>& internalField,
    const deviceMesh& mesh,
    const word& type,
    const Type value
)
:
    Foam::deviceTransformPatchField<Type>::deviceTransformPatchField
    (
        boundaryMeshPatch,
        internalField,
        mesh,
        type,
        value
    )
{}


template<class Type>
Foam::deviceBasicSymmetryPatchField<Type>::deviceBasicSymmetryPatchField
(
    const deviceBasicSymmetryPatchField<Type>& ptf
)
:
    deviceTransformPatchField<Type>(ptf)
{}


/* template<class Type>
Foam::deviceBasicSymmetryPatchField<Type>::deviceBasicSymmetryPatchField
(
    const deviceBasicSymmetryPatchField<Type>& ptf,
    const DimensionedField<Type, volMesh>& iF
)
:
    deviceTransformPatchField<Type>(ptf, iF)
{} */

// * * * * * * * * * * * * * Private Member Functions  * * * * * * * * * * * //

// Return field with the patch face unit normals
template<class Type>
Foam::tmp<Foam::deviceField<Foam::vector>>
Foam::deviceBasicSymmetryPatchField<Type>::nf() const
{
    const auto& patchSf = this->mesh().Sf().boundaryField()[this->patch().index()];
    const auto& patchMagSf = this->mesh().magSf().boundaryField()[this->patch().index()];
    return patchSf/patchMagSf;
}

// * * * * * * * * * * * * * * * Member Functions  * * * * * * * * * * * * * //

template<class Type>
Foam::tmp<Foam::deviceField<Type>>
Foam::deviceBasicSymmetryPatchField<Type>::snGrad() const
{
    tmp<deviceField<vector>> tnHat = this->nf();
    deviceField<vector>& nHat = tnHat.ref();

    const deviceField<Type> iF(this->patchInternalField());

    tmp<deviceField<scalar>> tdeltaCoeffs =  tmp<deviceField<scalar>>::New(this->mesh().deltaCoeffs().boundaryField()[this->patch().index()]);
    deviceField<scalar>& deltaCoeffs = tdeltaCoeffs.ref();

    tmp<deviceField<tensor>> teye = tmp<deviceField<tensor>>::New(this->size(), I);
    deviceField<tensor>& eye = teye.ref();

    tmp<deviceField<tensor>> tsqrnHat = sqr(nHat);
    deviceField<tensor>& sqrnHat = tsqrnHat.ref();

    sqrnHat *= -2.0;
    sqrnHat += eye;

    tmp<deviceField<Type>> tres = tmp<deviceField<Type>>::New(iF);
    deviceField<Type>& res = tres.ref();

    transform(sqrnHat, res);

    res -= iF;
    res *= this->mesh().deltaCoeffs().boundaryField()[this->patch().index()];
    res /= 2.0;

    return tres;

    /* return
        (transform(I - 2.0*sqr(nHat), iF) - iF)
       *(this->patch().deltaCoeffs()/2.0); */
}


template<class Type>
void Foam::deviceBasicSymmetryPatchField<Type>::evaluate(const Pstream::commsTypes)
{
    if (!this->updated())
    {
        this->updateCoeffs();
    }

    tmp<deviceField<vector>> tnHat = this->nf();
    deviceField<vector>& nHat = tnHat.ref();

    const deviceField<Type> iF(this->patchInternalField());

    tmp<deviceField<tensor>> teye = tmp<deviceField<tensor>>::New(this->size(), I);
    deviceField<tensor>& eye = teye.ref();

    tmp<deviceField<tensor>> tsqrnHat = sqr(nHat);
    deviceField<tensor>& sqrnHat = tsqrnHat.ref();

    sqrnHat *= -2.0;
    sqrnHat += eye;

    tmp<deviceField<Type>> tres = tmp<deviceField<Type>>::New(iF);
    deviceField<Type>& res = tres.ref();

    transform(sqrnHat, res);

    res += iF;
    res /= 2.0;

    deviceField<Type>::operator=
    (
        res // (iF + transform(I - 2.0*sqr(nHat), iF))/2.0
    );

    deviceTransformPatchField<Type>::evaluate();
}


template<class Type>
Foam::tmp<Foam::deviceField<Type>>
Foam::deviceBasicSymmetryPatchField<Type>::snGradTransformDiag() const
{

    tmp<deviceField<vector>> tnHat = this->nf();
    deviceField<vector>& nHat = tnHat.ref();

    tmp<deviceField<vector>> tdiag = tmp<deviceField<vector>>::New(nHat.size());
    deviceField<vector>& diag = tdiag.ref();

    for (label cmpt = 0; cmpt < pTraits<vector>::nComponents; ++cmpt)
    {
        tmp<deviceField<scalar>> tnHatComp = nHat.component(cmpt);
        deviceField<scalar>& nHatComp = tnHatComp.ref();
        tmp<deviceField<scalar>> tmagnHat = mag(nHatComp);
        deviceField<scalar>& magnHat = tmagnHat.ref();
        diag.replace(cmpt, magnHat);
    }

    tmp<deviceField<Type>> tdiagPow = this->pow(diag);
    // deviceField<Type>& diagPow = tdiagPow.ref();

    // return transformFieldMask<Type>(diagPow);
    return tdiagPow;
}

// * * * * * * * * * * * *  Explicit instantiations * * * * * * * * * * * *  //

template class Foam::deviceBasicSymmetryPatchField<Foam::scalar>;
template class Foam::deviceBasicSymmetryPatchField<Foam::vector>;
template class Foam::deviceBasicSymmetryPatchField<Foam::tensor>;

template<>
Foam::tmp<Foam::deviceField<Foam::scalar>>
Foam::deviceBasicSymmetryPatchField<Foam::scalar>::snGrad() const
{
    return tmp<deviceField<scalar>>::New(size(), Zero);
}


template<>
void Foam::deviceBasicSymmetryPatchField<Foam::scalar>::evaluate
(
    const Pstream::commsTypes
)
{
    if (!updated())
    {
        updateCoeffs();
    }

    deviceField<scalar>::operator=(patchInternalField());
    deviceTransformPatchField<scalar>::evaluate();
}

namespace Foam
{

    template<>
    tmp<deviceField<scalar>>
    deviceBasicSymmetryPatchField<scalar>::pow
    (
        const deviceField<vector>& fld
    ) const
    {
        return tmp<deviceField<scalar>>::New(this->size(), One);
    }
    template<>
    tmp<deviceField<vector>>
    deviceBasicSymmetryPatchField<vector>::pow
    (
        const deviceField<vector>& fld
    ) const
    {
        return tmp<deviceField<vector>>::New(fld);
    }
    template<>
    tmp<deviceField<tensor>>
    deviceBasicSymmetryPatchField<tensor>::pow
    (
        const deviceField<vector>& fld
    ) const
    {
        return sqr(fld);
    }

}  // End namespace Foam

// ************************************************************************* //

/*---------------------------------------------------------------------------* \
-------------------------------------------------------------------------------
    Copyright (C) 2011-2016, 2019 OpenFOAM Foundation
    Copyright (C) 2019-2022 OpenCFD Ltd.
    Copyright (C) 2023-2024 Cineca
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

#include "fvPatchFieldMapper.H"
#include "volFields.H"
#include "wallFvPatch.H"
#include "deviceturbulenceModel.H"
#include "deviceGeometricField.H"
#include "addToRunTimeSelectionTable.H"
#include "devicenutWallFunctionFvPatchScalarField.H"

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

namespace Foam
{
    defineTypeNameAndDebug(devicenutWallFunctionFvPatchScalarField, 0);
}

// * * * * * * * * * * * * Protected Member Functions  * * * * * * * * * * * //

void Foam::devicenutWallFunctionFvPatchScalarField::checkType()
{
    //if (!isA<wallFvPatch>(patch()))
    //{
    //    FatalErrorInFunction
    //        << "Invalid wall function specification" << nl
    //        << "    Patch type for patch " << patch().name()
    //        << " must be wall" << nl
    //        << "    Current patch type is " << patch().type() << nl << endl
    //        << abort(FatalError);
    //}
}


const Foam::deviceVolVectorField& Foam::devicenutWallFunctionFvPatchScalarField::U
(
    const deviceturbulenceModel& turb
) const
{
    //if (UName_ == word::null)
    //{
        return turb.U();
    //}

    //return db().lookupObject<volVectorField>(UName_);
}


void Foam::devicenutWallFunctionFvPatchScalarField::writeLocalEntries
(
    Ostream& os
) const
{
    os.writeEntryIfDifferent<word>("U", word::null, UName_);
    wallCoeffs_.writeEntries(os);
}


// * * * * * * * * * * * * * * * * Constructors  * * * * * * * * * * * * * * //
Foam::devicenutWallFunctionFvPatchScalarField::devicenutWallFunctionFvPatchScalarField
(
    const devicePatch& boundaryMeshPatch,
    const deviceScalarField& internalField,
    const deviceMesh& mesh,
    const word& type,
    const scalar* srcData
)
:
    deviceFixedValuePatchField<scalar>
    (
        boundaryMeshPatch,
        internalField,
        mesh,
        type,
        srcData
    ),
    UName_(),
    wallCoeffs_()
{
    checkType();
}

Foam::devicenutWallFunctionFvPatchScalarField::devicenutWallFunctionFvPatchScalarField
(
    const devicePatch& boundaryMeshPatch,
    const deviceScalarField& internalField,
    const deviceMesh& mesh,
    const word& type,
    const dictionary& dict,
    const scalar* srcData
)
:
    deviceFixedValuePatchField<scalar>
    (
        boundaryMeshPatch,
        internalField,
        mesh,
        type,
	dict,
        srcData
    ),
    UName_(),
    wallCoeffs_()
{
    checkType();
}

Foam::devicenutWallFunctionFvPatchScalarField::devicenutWallFunctionFvPatchScalarField
(
    const devicePatch& boundaryMeshPatch,
    const deviceScalarField& internalField,
    const deviceMesh& mesh,
    const word& type,
    const scalar value
)
:
    deviceFixedValuePatchField<scalar>
    (
        boundaryMeshPatch,
        internalField,
        mesh,
        type,
        value
    ),
    UName_(),
    wallCoeffs_()
{
    checkType();
}

//Foam::nutWallFunctionFvPatchScalarField::nutWallFunctionFvPatchScalarField
//(
//    const fvPatch& p,
//    const DimensionedField<scalar, volMesh>& iF
//)
//:
//    fixedValueFvPatchScalarField(p, iF),
//    UName_(word::null),
//    wallCoeffs_()
//{
//    checkType();
//}
//
//
//Foam::nutWallFunctionFvPatchScalarField::nutWallFunctionFvPatchScalarField
//(
//    const nutWallFunctionFvPatchScalarField& ptf,
//    const fvPatch& p,
//    const DimensionedField<scalar, volMesh>& iF,
//    const fvPatchFieldMapper& mapper
//)
//:
//    fixedValueFvPatchScalarField(ptf, p, iF, mapper),
//    UName_(ptf.UName_),
//    wallCoeffs_(ptf.wallCoeffs_)
//{
//    checkType();
//}
//
//
//Foam::nutWallFunctionFvPatchScalarField::nutWallFunctionFvPatchScalarField
//(
//    const fvPatch& p,
//    const DimensionedField<scalar, volMesh>& iF,
//    const dictionary& dict
//)
//:
//    fixedValueFvPatchScalarField(p, iF, dict),
//    UName_(dict.getOrDefault<word>("U", word::null)),
//    wallCoeffs_(dict)
//{
//    checkType();
//}


Foam::devicenutWallFunctionFvPatchScalarField::devicenutWallFunctionFvPatchScalarField
(
    const devicenutWallFunctionFvPatchScalarField& wfpsf
)
:
    deviceFixedValuePatchField<scalar>(wfpsf),
    UName_(wfpsf.UName_),
    wallCoeffs_(wfpsf.wallCoeffs_)
{
    checkType();
}


//Foam::nutWallFunctionFvPatchScalarField::nutWallFunctionFvPatchScalarField
//(
//    const nutWallFunctionFvPatchScalarField& wfpsf,
//    const DimensionedField<scalar, volMesh>& iF
//)
//:
//    fixedValueFvPatchScalarFVield(wfpsf, iF),
//    UName_(wfpsf.UName_),
//    wallCoeffs_(wfpsf.wallCoeffs_)
//{
//    checkType();
//}


// * * * * * * * * * * * * * * * Member Functions  * * * * * * * * * * * * * //

const Foam::devicenutWallFunctionFvPatchScalarField&
Foam::devicenutWallFunctionFvPatchScalarField::nutw
(
    const deviceturbulenceModel& turbModel,
    const label patchi
)
{
    return
        refCast<const devicenutWallFunctionFvPatchScalarField>
        (
            turbModel.nut()().boundaryField()[patchi],
            patchi
        );
}


void Foam::devicenutWallFunctionFvPatchScalarField::updateCoeffs()
{
    if (updated())
    {
        return;
    }

    operator==(calcNut());

    deviceFixedValuePatchField<scalar>::updateCoeffs();
}


//void Foam::devicenutWallFunctionFvPatchScalarField::write
//(
//    Ostream& os
//) const
//{
//    fvPatchField<scalar>::write(os);
//    writeLocalEntries(os);
//}


// ************************************************************************* //

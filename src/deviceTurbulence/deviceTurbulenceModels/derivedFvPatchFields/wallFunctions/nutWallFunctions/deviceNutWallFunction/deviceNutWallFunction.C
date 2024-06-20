/*---------------------------------------------------------------------------*\
-------------------------------------------------------------------------------
    Copyright (C) 2023-2024 CINECA
    Copyright (C) 2011-2017 OpenFOAM Foundation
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

#include "deviceNutWallFunction.H"
#include "fvPatchFieldMapper.H"
#include "volFields.H"
#include "wallFvPatch.H"
#include "deviceGeometricField.H"
#include "deviceTurbulenceModel.H"
#include "addToRunTimeSelectionTable.H"

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

namespace Foam
{
    defineTypeNameAndDebug(deviceNutWallFunction, 0);
}

// * * * * * * * * * * * * Protected Member Functions  * * * * * * * * * * * //

void Foam::deviceNutWallFunction::checkType()
{
    /* if (!isA<wallFvPatch>(patch()))
    {
        FatalErrorInFunction
            << "Invalid wall function specification" << nl
            << "    Patch type for patch " << patch().name()
            << " must be wall" << nl
            << "    Current patch type is " << patch().type() << nl << endl
            << abort(FatalError);
    } */
}


const Foam::deviceVolVectorField& Foam::deviceNutWallFunction::U
(
    const deviceTurbulenceModel& turb
) const
{
    // if (UName_.empty())
    // {
        return turb.U();
    // }

    // return db().lookupObject<deviceVolVectorField>(UName_);
}


void Foam::deviceNutWallFunction::writeLocalEntries
(
    Ostream& os
) const
{
    os.writeEntryIfDifferent<word>("U", word::null, UName_);
    wallCoeffs_.writeEntries(os);
}


// * * * * * * * * * * * * * * * * Constructors  * * * * * * * * * * * * * * //

Foam::deviceNutWallFunction::deviceNutWallFunction
(
    const devicePatch& boundaryMeshPatch,
    const deviceField<scalar>& internalField,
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
    wallCoeffs_(),
    turbModel_(nullptr)
{
    checkType();
}

Foam::deviceNutWallFunction::deviceNutWallFunction
(
    const devicePatch& boundaryMeshPatch,
    const deviceField<scalar>& internalField,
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
    wallCoeffs_(),
    turbModel_(nullptr)
{
    checkType();
}

/* Foam::deviceNutWallFunction::deviceNutWallFunction
(
    const deviceNutWallFunction& patchField,
    const devicePatch& boundaryMeshPatch,
    const deviceField<scalar>& internalField,
    const deviceMesh& mesh,
    const fvPatchFieldMapper& mapper
)
:
    deviceFixedValuePatchField<scalar>
    (
        patchField,
        boundaryMeshPatch,
        internalField,
        mesh,
        mapper
    ),
    UName_(patchField.UName_),
    wallCoeffs_(patchField.wallCoeffs_)
{
    checkType();
} */


/* Foam::deviceNutWallFunction::deviceNutWallFunction
(
    const devicePatch& boundaryMeshPatch,
    const deviceField<scalar>& internalField,
    const deviceMesh& mesh,
    const dictionary& dict
)
:
    deviceFixedValuePatchField<scalar>
    (
        boundaryMeshPatch,
        internalField,
        mesh,
        dict
    ),
    UName_(dict.getOrDefault<word>("U", word::null)),
    wallCoeffs_(dict)
{
    checkType();
} */


Foam::deviceNutWallFunction::deviceNutWallFunction
(
    const deviceNutWallFunction& wfpsf
)
:
    deviceFixedValuePatchField<scalar>(wfpsf),
    UName_(wfpsf.UName_),
    wallCoeffs_(wfpsf.wallCoeffs_)
{
    checkType();
}


/* Foam::deviceNutWallFunction::deviceNutWallFunction
(
    const deviceNutWallFunction& wfpsf,
    const deviceField<scalar>& internalField,
    const deviceMesh& mesh
)
:
    deviceFixedValuePatchField<scalar>(wfpsf, internalField, mesh),
    UName_(wfpsf.UName_),
    wallCoeffs_(wfpsf.wallCoeffs_)
{
    checkType();
} */


// * * * * * * * * * * * * * * * Member Functions  * * * * * * * * * * * * * //

const Foam::deviceNutWallFunction&
Foam::deviceNutWallFunction::nutw
(
    const deviceTurbulenceModel& turbModel,
    const label patchi
)
{
    return
        refCast<const deviceNutWallFunction>
        (
            turbModel.nut()().boundaryField()[patchi],
            patchi
        );
}


void Foam::deviceNutWallFunction::updateCoeffs()
{
    if (updated())
    {
        return;
    }

    operator==(calcNut());

    deviceFixedValuePatchField<scalar>::updateCoeffs();
}


/* void Foam::deviceNutWallFunction::write
(
    Ostream& os
) const
{
    fvPatchField<scalar>::write(os);
    writeLocalEntries(os);
} */


// ************************************************************************* //


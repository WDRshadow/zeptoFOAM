/*---------------------------------------------------------------------------*\
-------------------------------------------------------------------------------
    Copyright (C) 2011-2017 OpenFOAM Foundation
    Copyright (C) 2016-2020 OpenCFD Ltd.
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

#include "deviceMaxDeltaxyz.H"
#include "addToRunTimeSelectionTable.H"

// * * * * * * * * * * * * * * Static Data Members * * * * * * * * * * * * * //

namespace Foam
{
namespace LESModels
{
    defineTypeNameAndDebug(deviceMaxDeltaxyz, 0);
    addToRunTimeSelectionTable(deviceLESdelta, deviceMaxDeltaxyz, dictionary);
}
}


// * * * * * * * * * * * * * Private Member Functions  * * * * * * * * * * * //

void Foam::LESModels::deviceMaxDeltaxyz::calcDelta()
{
    const fvMesh& mesh = turbulenceModel_.mesh().openFoamMesh();

    label nD = mesh.nGeometricD();
    volScalarField foamDelta
    (
        IOobject
        (
            "foamdelta",
            turbulenceModel_.mesh().openFoamMesh().time().timeName(),
            turbulenceModel_.mesh().openFoamMesh(),
            IOobject::NO_READ,
            IOobject::NO_WRITE
        ),
        turbulenceModel_.mesh().openFoamMesh(),
        dimensionedScalar(word::null, dimLength, SMALL)
    );

    const cellList& cells = mesh.cells();
    const vectorField& cellC = mesh.cellCentres();
    const vectorField& faceC = mesh.faceCentres();
    const vectorField faceN(mesh.faceAreas()/mag(mesh.faceAreas()));
    scalarField hmax(cells.size());

    forAll(cells, celli)
    {
        scalar deltaMaxTmp = 0.0;
        const labelList& cFaces = cells[celli];
        const point& cc = cellC[celli];

        forAll(cFaces, cFacei)
        {
            label facei = cFaces[cFacei];
            const point& fc = faceC[facei];
            const vector& n = faceN[facei];

            scalar tmp = mag(n & (fc - cc));
            if (tmp > deltaMaxTmp)
            {
                deltaMaxTmp = tmp;
            }
        }

        hmax[celli] = deltaCoeff_*deltaMaxTmp;
    }

    if (nD == 3)
    {
        foamDelta.primitiveFieldRef() = hmax;
        delta_ = deviceVolScalarField("delta", turbulenceModel_.mesh(), foamDelta);

    }
    else if (nD == 2)
    {
        WarningInFunction
            << "Case is 2D, LES is not strictly applicable" << nl
            << endl;

        foamDelta.primitiveFieldRef() = hmax;
        delta_ = deviceVolScalarField("delta", turbulenceModel_.mesh(), foamDelta);

    }
    else
    {
        FatalErrorInFunction
            << "Case is not 3D or 2D, LES is not applicable"
            << exit(FatalError);
    }


    // Handle coupled boundaries
    delta_.correctBoundaryConditions();
}


// * * * * * * * * * * * * * * * * Constructors  * * * * * * * * * * * * * * //

Foam::LESModels::deviceMaxDeltaxyz::deviceMaxDeltaxyz
(
    const word& name,
    const deviceturbulenceModel& turbulence,
    const dictionary& dict
)
:
    deviceLESdelta(name, turbulence),
    deltaCoeff_
    (
        dict.optionalSubDict(type() + "Coeffs").getOrDefault<scalar>
        (
            "deltaCoeff",
            2
        )
    )
{
    calcDelta();
}


// * * * * * * * * * * * * * * * Member Functions  * * * * * * * * * * * * * //

void Foam::LESModels::deviceMaxDeltaxyz::read(const dictionary& dict)
{
    dict.optionalSubDict(type() + "Coeffs").readIfPresent<scalar>
    (
        "deltaCoeff",
        deltaCoeff_
    );

    calcDelta();
}


void Foam::LESModels::deviceMaxDeltaxyz::correct()
{
    if (turbulenceModel_.mesh().openFoamMesh().changing())
    {
        calcDelta();
    }
}


// ************************************************************************* //

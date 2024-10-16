/*---------------------------------------------------------------------------*\
-------------------------------------------------------------------------------
    Copyright (C) 2023-2024 CINECA
    Copyright (C) 2011-2017 OpenFOAM Foundation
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

#include "deviceGeometricField.H"
#include "deviceGeometricScalarField.H"
#include "deviceField.H"

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

namespace Foam
{

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

tmp<deviceSurfaceScalarField>
pos0
(
    const deviceSurfaceScalarField& sf
)
{
    tmp<deviceSurfaceScalarField> tsf
    (
        new deviceSurfaceScalarField
        (
            "sf-pos0",
            sf.mesh()
        )
    );

    deviceSurfaceScalarField& osf = tsf.ref();
    osf.internalField() = fpos0(sf.internalField()).ref();

    for (Foam::label patchi = 0; patchi < sf.boundaryField().numPatches(); ++patchi)
    {
        osf.boundaryField()[patchi] = fpos0(sf.boundaryField()[patchi]).ref();
    }

    return tsf;
}

tmp<deviceVolScalarField>
sqrt
(
    const deviceVolScalarField& sf
)
{
    tmp<deviceVolScalarField> tsf
    (
        new deviceVolScalarField
        (
            "sf-sqrt",
            sf.mesh()
        )
    );

    deviceVolScalarField& osf = tsf.ref();
    osf.internalField() = sqrt(sf.internalField()).ref();

    for (Foam::label patchi = 0; patchi < sf.boundaryField().numPatches(); ++patchi)
    {
        osf.boundaryField()[patchi] = sqrt(sf.boundaryField()[patchi]).ref();
    }

    return tsf;
}

tmp<deviceVolScalarField>
max
(
    const tmp<deviceVolScalarField>& fld1,
    const tmp<deviceVolScalarField>& fld2
)
{
    tmp<deviceVolScalarField> tsf
    (
        new deviceVolScalarField
        (
            "sf-max",
            fld1().mesh()
        )
    );

    deviceVolScalarField& osf = tsf.ref();
    osf.internalField() = max(fld1().internalField(), fld2().internalField()).ref();

    for (Foam::label patchi = 0; patchi < fld1().boundaryField().numPatches(); ++patchi)
    {
        osf.boundaryField()[patchi] = max(fld1().boundaryField()[patchi], fld2().boundaryField()[patchi]).ref();
    }

    return tsf;
}

tmp<deviceVolScalarField>
max
(
    const deviceVolScalarField& fld,
    const dimensionedScalar& val
)
{
    tmp<deviceVolScalarField> tfldMod
    (
        new deviceVolScalarField
        (
            "sf-max",
            fld.mesh()
        )
    );
    deviceVolScalarField& fldMod = tfldMod.ref();
    fldMod.internalField() = max(fld.internalField(), val.value())();

    for(label patchi=0; patchi<fld.boundaryField().numPatches(); ++patchi)
    {
        fldMod.boundaryField()[patchi] = max(fld.boundaryField()[patchi], val.value())();
    }

    return tfldMod;
}

tmp<deviceVolScalarField>
max
(
    deviceVolScalarField& fld,
    const dimensionedScalar& val
)
{
    return max(const_cast<const deviceVolScalarField&>(fld), val);
}

scalar min(const deviceVolScalarField& fld)
{
    scalar minValue = gMin(fld.internalField());
    for(label patchi=0; patchi<fld.boundaryField().numPatches(); ++patchi)
    {
        minValue = min(gMin(fld.boundaryField()[patchi]), minValue);
    }
    return minValue;
}

scalar max(const deviceVolScalarField& fld)
{
    scalar maxValue = gMax(fld.internalField());
    for(label patchi=0; patchi<fld.boundaryField().numPatches(); ++patchi)
    {
        maxValue = max(gMax(fld.boundaryField()[patchi]), maxValue);
    }
    return maxValue;
}

tmp<deviceVolScalarField>
min
(
    const tmp<deviceVolScalarField>& fld1,
    const tmp<deviceVolScalarField>& fld2
)
{
    tmp<deviceVolScalarField> tsf
    (
        new deviceVolScalarField
        (
            "sf-min",
            fld1().mesh()
        )
    );

    deviceVolScalarField& osf = tsf.ref();
    osf.internalField() = min(fld1().internalField(), fld2().internalField()).ref();

    for (Foam::label patchi = 0; patchi < fld1().boundaryField().numPatches(); ++patchi)
    {
        osf.boundaryField()[patchi] = min(fld1().boundaryField()[patchi], fld2().boundaryField()[patchi]).ref();
    }

    return tsf;
}

tmp<deviceVolScalarField>
min
(
    const deviceVolScalarField& fld,
    const dimensionedScalar& val
)
{
    tmp<deviceVolScalarField> tfldMod
    (
        new deviceVolScalarField
        (
            "sf-min",
            fld.mesh()
        )
    );
    deviceVolScalarField& fldMod = tfldMod.ref();
    fldMod.internalField() = min(fld.internalField(), val.value())();

    for(label patchi=0; patchi<fld.boundaryField().numPatches(); ++patchi)
    {
        fldMod.boundaryField()[patchi] = min(fld.boundaryField()[patchi], val.value())();
    }

    return tfldMod;
}

tmp<deviceVolScalarField>
min
(
    deviceVolScalarField& fld,
    const dimensionedScalar& val
)
{
    return min(const_cast<const deviceVolScalarField&>(fld), val);
}

scalar min(const deviceVolScalarField& fld)
{
    scalar minValue = min(fld.internalField());
    for(label patchi=0; patchi<fld.boundaryField().numPatches(); ++patchi)
    {
        minValue = min(min(fld.boundaryField()[patchi]), minValue);
    }
    if(UPstream::parRun())
    {
        reduce(minValue, minOp<scalar>(), UPstream::msgType(), UPstream::worldComm);
    }
    return minValue;
}

scalar max(const deviceVolScalarField& fld)
{
    scalar maxValue = max(fld.internalField());
    for(label patchi=0; patchi<fld.boundaryField().numPatches(); ++patchi)
    {
        maxValue = max(max(fld.boundaryField()[patchi]), maxValue);
    }
    if(UPstream::parRun())
    {
        reduce(maxValue, maxOp<scalar>(), UPstream::msgType(), UPstream::worldComm);
    }
    return maxValue;
}

}

// ************************************************************************* //

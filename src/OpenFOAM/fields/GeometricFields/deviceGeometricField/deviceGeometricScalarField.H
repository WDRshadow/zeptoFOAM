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

Class
    deviceGeometricScalarField

Description
    Scalar specific part of the implementation of GeometricField.

SourceFiles
    deviceGeometricScalarField.H
    deviceGeometricScalarField.C
*/

#ifndef device_Geometric_Scalar_Field_H
#define device_Geometric_Scalar_Field_H

#include "tmp.H"
#include "deviceSurfaceFieldsFwd.H"
#include "volMesh.H"
#include "surfaceMesh.H"
#include "fvPatchField.H"
#include "fvsPatchField.H"

namespace Foam
{

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //
//
//- Compute the pos0 of a deviceGeometricField
tmp<deviceSurfaceScalarField> pos0(const deviceSurfaceScalarField& fld);

//- Compute the sqrt of a deviceGeometricField
tmp<deviceVolScalarField> sqrt(const deviceVolScalarField& fld);

//- Compute the sqrt of a deviceGeometricField
tmp<deviceVolScalarField> max(const tmp<deviceVolScalarField>& fld1, const tmp<deviceVolScalarField>& fld2);

//- For each element of the field, substitution of the maximum between val and fld[i]
tmp<deviceVolScalarField> max(const deviceVolScalarField& fld, const dimensionedScalar& val);
tmp<deviceVolScalarField> max(deviceVolScalarField& fld, const dimensionedScalar& val);

//- Compute the min/max of a geometric field
scalar min(const deviceVolScalarField& fld);
scalar max(const deviceVolScalarField& fld);

//- Device volume scalar field min functions
tmp<deviceVolScalarField> min(const tmp<deviceVolScalarField>& fld1, const tmp<deviceVolScalarField>& fld2);
tmp<deviceVolScalarField> min(const deviceVolScalarField& fld, const dimensionedScalar& val);
tmp<deviceVolScalarField> min(deviceVolScalarField& fld, const dimensionedScalar& val);

//- Compute the min/max of a geometric field
scalar min(const deviceVolScalarField& fld);
scalar max(const deviceVolScalarField& fld);

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

} // End namespace Foam

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

#endif

// ************************************************************************* //

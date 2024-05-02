/*---------------------------------------------------------------------------*\
  =========                 |
  \\      /  F ield         | OpenFOAM: The Open Source CFD Toolbox
   \\    /   O peration     |
    \\  /    A nd           | www.openfoam.com
     \\/     M anipulation  |
-------------------------------------------------------------------------------
    Copyright (C) 2011 OpenFOAM Foundation
    Copyright (C) 2018-2022 OpenCFD Ltd.
-------------------------------------------------------------------------------
License
    This file is part of OpenFOAM.

    OpenFOAM is free software: you can redistribute it and/or modify it
    under the terms of the GNU General Public License as published by
    the Free Software Foundation, either version 3 of the License, or
    (at your option) any later version.

    OpenFOAM is distributed in the hope that it will be useful, but WITHOUT
    ANY WARRANTY; without even the implied warranty of MERCHANTABILITY or
    FITNESS FOR A PARTICULAR PURPOSE.  See the GNU General Public License
    for more details.

    You should have received a copy of the GNU General Public License
    along with OpenFOAM.  If not, see <http://www.gnu.org/licenses/>.

Description
    Forwards and collection of common volume field types

SourceFiles
    deviceVolFields.C

\*---------------------------------------------------------------------------*/

#ifndef Foam_deviceVolFieldsFwd_H
#define Foam_deviceVolFieldsFwd_H

#include "fieldTypes.H"

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

namespace Foam
{

// Geometric field (internal + boundary)
template <class Type, template<class> class PatchField, class GeoMesh> class deviceGeometricField;


// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //


//- A volume field for a given type
// template<class Type>
// using deviceVolumeField = deviceGeometricField<Type, fvPatchField, volMesh>;


// Typedefs

typedef deviceGeometricField<scalar, fvPatchField, volMesh> deviceVolScalarField;
typedef deviceGeometricField<vector, fvPatchField, volMesh> deviceVolVectorField;
typedef deviceGeometricField<tensor, fvPatchField, volMesh> deviceVolTensorField;


} // End namespace Foam

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

#endif

// ************************************************************************* //

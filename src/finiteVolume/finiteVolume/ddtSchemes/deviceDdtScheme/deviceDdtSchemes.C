/*---------------------------------------------------------------------------*\
  =========                 |
  \\      /  F ield         | OpenFOAM: The Open Source CFD Toolbox
   \\    /   O peration     |
    \\  /    A nd           | www.openfoam.com
     \\/     M anipulation  |
-------------------------------------------------------------------------------
    Copyright (C) 2011 OpenFOAM Foundation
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
    Abstract base class for finite volume calculus ddt schemes.

\*---------------------------------------------------------------------------*/

#include "deviceDdtScheme.H"
#include "deviceField.H"

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

namespace Foam
{

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

namespace fv
{

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //
// Define the constructor function hash tables

#define makedeviceDdtdeviceFieldTypeScheme(Type)                         \
    typedef deviceDdtScheme<Type> deviceDdtScheme##Type;                 \
    defineTemplateRunTimeSelectionTable(deviceDdtScheme##Type, Istream);

#define makefvcDdtPhiCoeff(Type)                                 \
template tmp<deviceSurfaceScalarField>                         \
deviceDdtScheme<Type>::fvcDdtPhiCoeff                            \
(                                                                \
    const deviceGeometricField<Type, fvPatchField, volMesh>& U,                            \
    const typename deviceDdtScheme<Type>::fluxFieldType& phi,    \
    const typename deviceDdtScheme<Type>::fluxFieldType& phiCorr \
)

#define makedeviceDdtScheme                     \
    makedeviceDdtdeviceFieldTypeScheme(scalar); \
    makedeviceDdtdeviceFieldTypeScheme(vector); \
    makefvcDdtPhiCoeff(scalar);                 \
    makefvcDdtPhiCoeff(vector);


} // End namespace fv

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

} // End namespace Foam

// ************************************************************************* //

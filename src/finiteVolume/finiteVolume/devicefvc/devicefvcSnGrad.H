/*---------------------------------------------------------------------------*\
-------------------------------------------------------------------------------
    Copyright (C) 2011-2016 OpenFOAM Foundation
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

InNamespace
    Foam::devicefvc

Description
    Calculate the snGrad of the given deviceVolField.

SourceFiles
    devicefvcSnGrad.C

\*---------------------------------------------------------------------------*/

#ifndef devicefvcSnGrad_H
#define devicefvcSnGrad_H

#include "deviceVolFieldsFwd.H"
#include "deviceSurfaceFieldsFwd.H"

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

namespace Foam
{

/*---------------------------------------------------------------------------*\
                  Namespace devicefvc functions Declaration
\*---------------------------------------------------------------------------*/

namespace devicefvc
{

    template<class Type>
    tmp<deviceGeometricField<Type, fvsPatchField, surfaceMesh>> snGrad
    (
        const deviceGeometricField<Type, fvPatchField, volMesh>&,
        const word& name
    );

    template<class Type>
    tmp<deviceGeometricField<Type, fvsPatchField, surfaceMesh>> snGrad
    (
        const tmp<deviceGeometricField<Type, fvPatchField, volMesh>>&,
        const word& name
    );

    template<class Type>
    tmp<deviceGeometricField<Type, fvsPatchField, surfaceMesh>> snGrad
    (
        const deviceGeometricField<Type, fvPatchField, volMesh>&
    );

    template<class Type>
    tmp<deviceGeometricField<Type, fvsPatchField, surfaceMesh>> snGrad
    (
        const tmp<deviceGeometricField<Type, fvPatchField, volMesh>>&
    );

} // End namespace devicefvc

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

} // End namespace Foam

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

#ifdef NoRepository
    #include "devicefvcSnGrad.C"
#endif

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

#endif

// ************************************************************************* //

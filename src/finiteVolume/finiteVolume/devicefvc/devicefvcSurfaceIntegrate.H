/*---------------------------------------------------------------------------*\
  =========                 |
  \\      /  F ield         | OpenFOAM: The Open Source CFD Toolbox
   \\    /   O peration     |
    \\  /    A nd           | www.openfoam.com
     \\/     M anipulation  |
-------------------------------------------------------------------------------
    Copyright (C) 2011-2016 OpenFOAM Foundation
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

InNamespace
    Foam::devicefvc

Description
    Surface integrate surfaceField creating a volField.
    Surface sum a surfaceField creating a volField.

SourceFiles
    devicefvcSurfaceIntegrate.C

\*---------------------------------------------------------------------------*/


#ifndef devicefvcSurfaceIntegrate_H
#define devicefvcSurfaceIntegrate_H

#include "deviceGeometricField.H"
#include "devicefvcSurfaceIntegrateExecutor.H"

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

namespace Foam
{

/*---------------------------------------------------------------------------*\
                     Namespace devicefvc functions Declaration
\*---------------------------------------------------------------------------*/

namespace devicefvc
{

    template<class Type>
    void surfaceIntegrate
    (
        deviceGeometricField<Type, fvPatchField, volMesh>&,
        const deviceGeometricField<Type, fvsPatchField, surfaceMesh>&
    );

    template<class Type>
    tmp<deviceGeometricField<Type, fvPatchField, volMesh>>
    surfaceIntegrate
    (
        const deviceGeometricField<Type, fvsPatchField, surfaceMesh>&
    );

    template<class Type>
    tmp<deviceGeometricField<Type, fvPatchField, volMesh>>
    surfaceIntegrate
    (
        const tmp<deviceGeometricField<Type, fvsPatchField, surfaceMesh>>&
    );

    /*template<class Type>
    tmp<GeometricField<Type, fvPatchField, volMesh>> surfaceSum
    (
        const GeometricField<Type, fvsPatchField, surfaceMesh>&
    );

    template<class Type>
    tmp<GeometricField<Type, fvPatchField, volMesh>> surfaceSum
    (
        const tmp<GeometricField<Type, fvsPatchField, surfaceMesh>>&
    );*/

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

}  // End namespace devicefvc

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

} // End namespace Foam

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

#ifdef NoRepository
    #include "devicefvcSurfaceIntegrate.C"
#endif

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

#endif

// ************************************************************************* //

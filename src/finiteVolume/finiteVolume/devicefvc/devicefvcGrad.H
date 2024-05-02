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
    Calculate the gradient of the given field.

SourceFiles
    devicefvcGrad.C

\*---------------------------------------------------------------------------*/


#ifndef devicefvcGrad_H
#define devicefvcGrad_H

#include "deviceGeometricField.H"

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

namespace Foam
{

/*---------------------------------------------------------------------------*\
                     Namespace devicefvc functions Declaration
\*---------------------------------------------------------------------------*/

namespace devicefvc
{
    template <typename Type>
    tmp
    <
        deviceGeometricField
        <
            typename outerProduct<vector, Type>::type,
            fvPatchField, 
            volMesh
        >
    > grad
    (
        const deviceGeometricField<Type, fvsPatchField, surfaceMesh>&
    );

    template <typename Type>
    tmp
    <
        deviceGeometricField
        <
            typename outerProduct<vector, Type>::type,
            fvPatchField, 
            volMesh
        >
    > grad
    (
        const tmp<deviceGeometricField<Type, fvsPatchField, surfaceMesh>>&
    );

    template <typename Type>
    tmp
    <
        deviceGeometricField
        <
            typename outerProduct<vector, Type>::type,
            fvPatchField, 
            volMesh
        >
    > grad
    (
        const deviceGeometricField<Type, fvPatchField, volMesh>&,
        const word& name
    );

    template <typename Type>
    tmp
    <
        deviceGeometricField
        <
            typename outerProduct<vector, Type>::type,
            fvPatchField, 
            volMesh
        >
    > grad
    (
        const tmp<deviceGeometricField<Type, fvPatchField, volMesh>>&,
        const word& name
    );

    template <typename Type>
    tmp
    <
        deviceGeometricField
        <
            typename outerProduct<vector, Type>::type,
            fvPatchField, 
            volMesh
        >
    > grad
    (
        const deviceGeometricField<Type, fvPatchField, volMesh>&
    );

    template <typename Type>
    tmp
    <
        deviceGeometricField
        <
            typename outerProduct<vector, Type>::type,
            fvPatchField, 
            volMesh
        >
    > grad
    (
        const tmp<deviceGeometricField<Type, fvPatchField, volMesh>>&
    );
}


// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

} // End namespace Foam

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

#ifdef NoRepository
    #include "devicefvcGrad.C"
#endif

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

#endif

// ************************************************************************* //

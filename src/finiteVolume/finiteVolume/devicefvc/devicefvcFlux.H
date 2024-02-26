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
    Calculate the face-flux of the given field.

SourceFiles
    devicefvcFlux.C

\*---------------------------------------------------------------------------*/


#ifndef devicefvcFlux_H
#define devicefvcFlux_H

#include "deviceVolumeField.H"
#include "deviceSurfaceField.H"

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

namespace Foam
{

/*---------------------------------------------------------------------------*\
                     Namespace devicefvc functions Declaration
\*---------------------------------------------------------------------------*/

namespace devicefvc
{
    //- Return the face-flux field obtained from the given volVectorField
    template <template<class> class deviceField>
    tmp<deviceSurfaceField<deviceField, scalar>> flux(const deviceVolumeField<deviceField, vector>& vvf);

    //- Return the face-flux field obtained from the given tmp volVectorField
    template <template<class> class deviceField>
    tmp<deviceSurfaceField<deviceField, scalar>> flux(const tmp<deviceVolumeField<deviceField, vector>>& tvvf);

    /* template<class Type>
    tmp<GeometricField<Type, fvsPatchField, surfaceMesh>> flux
    (
        const surfaceScalarField&,
        const tmp<GeometricField<Type, fvPatchField, volMesh>>&
    );

    template<class Type>
    tmp<GeometricField<Type, fvsPatchField, surfaceMesh>> flux
    (
        const surfaceScalarField&,
        const GeometricField<Type, fvPatchField, volMesh>&,
        const word& name
    );

    template<class Type>
    tmp<GeometricField<Type, fvsPatchField, surfaceMesh>> flux
    (
        const tmp<surfaceScalarField>&,
        const GeometricField<Type, fvPatchField, volMesh>&,
        const word& name
    );

    template<class Type>
    tmp<GeometricField<Type, fvsPatchField, surfaceMesh>> flux
    (
        const surfaceScalarField&,
        const tmp<GeometricField<Type, fvPatchField, volMesh>>&,
        const word& name
    );

    template<class Type>
    tmp<GeometricField<Type, fvsPatchField, surfaceMesh>> flux
    (
        const tmp<surfaceScalarField>&,
        const tmp<GeometricField<Type, fvPatchField, volMesh>>&,
        const word& name
    );


    template<class Type>
    tmp<GeometricField<Type, fvsPatchField, surfaceMesh>> flux
    (
        const surfaceScalarField&,
        const GeometricField<Type, fvPatchField, volMesh>&
    );

    template<class Type>
    tmp<GeometricField<Type, fvsPatchField, surfaceMesh>> flux
    (
        const tmp<surfaceScalarField>&,
        const GeometricField<Type, fvPatchField, volMesh>&
    );

    template<class Type>
    tmp<GeometricField<Type, fvsPatchField, surfaceMesh>> flux
    (
        const surfaceScalarField&,
        const tmp<GeometricField<Type, fvPatchField, volMesh>>&
    );

    template<class Type>
    tmp<GeometricField<Type, fvsPatchField, surfaceMesh>> flux
    (
        const tmp<surfaceScalarField>&,
        const tmp<GeometricField<Type, fvPatchField, volMesh>>&
    ); */
}


// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

} // End namespace Foam

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

#ifdef NoRepository
    #include "devicefvcFlux.C"
#endif

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

#endif

// ************************************************************************* //

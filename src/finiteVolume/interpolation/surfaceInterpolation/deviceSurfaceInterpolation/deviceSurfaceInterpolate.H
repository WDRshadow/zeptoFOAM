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
    Surface Interpolation

SourceFiles
    deviceSurfaceInterpolate.C

\*---------------------------------------------------------------------------*/

#ifndef deviceSurfaceInterpolate_H
#define deviceSurfaceInterpolate_H

#include "tmp.H"
#include "one.H"
#include "deviceField.H"
#include "fvPatchField.H"
#include "fvsPatchField.H"
#include "volMesh.H"
#include "surfaceMesh.H"
#include "deviceVolFieldsFwd.H"
#include "deviceSurfaceFieldsFwd.H"
#include "deviceGeometricField.H"
#include "deviceSurfaceInterpolationScheme.H"


// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

namespace Foam
{

/*---------------------------------------------------------------------------*\
                     Namespace devicefvc functions Declaration
\*---------------------------------------------------------------------------*/

namespace devicefvc
{
    /*//- Return weighting factors for scheme given from Istream
    template<class Type>
    static tmp<surfaceInterpolationScheme<Type>> scheme
    (
        const surfaceScalarField& faceFlux,
        Istream& schemeData
    );

    //- Return weighting factors for scheme given by name in dictionary
    template<class Type>
    static tmp<surfaceInterpolationScheme<Type>> scheme
    (
        const surfaceScalarField& faceFlux,
        const word& name
    );

    //- Return weighting factors for scheme given from Istream
    template<class Type>
    static tmp<surfaceInterpolationScheme<Type>> scheme
    (
        const fvMesh& mesh,
        Istream& schemeData
    );*/

    //- Return weighting factors for scheme given by name in dictionary
    template<class Type>
    static tmp<deviceSurfaceInterpolationScheme<Type>> scheme
    (
        const fvMesh& mesh,
        const word& name
    );

    //- Interpolate field onto faces using scheme given by Istream
    /*template<class Type>
    static tmp<GeometricField<Type, fvsPatchField, surfaceMesh>> interpolate
    (
        const GeometricField<Type, fvPatchField, volMesh>& tvf,
        const surfaceScalarField& faceFlux,
        Istream& schemeData
    );

    //- Interpolate field onto faces using scheme given by name in fvSchemes
    template<class Type>
    static tmp<GeometricField<Type, fvsPatchField, surfaceMesh>> interpolate
    (
        const GeometricField<Type, fvPatchField, volMesh>& tvf,
        const surfaceScalarField& faceFlux,
        const word& name
    );

    //- Interpolate field onto faces using scheme given by name in fvSchemes
    template<class Type>
    static tmp<GeometricField<Type, fvsPatchField, surfaceMesh>> interpolate
    (
        const tmp<GeometricField<Type, fvPatchField, volMesh>>& tvf,
        const surfaceScalarField& faceFlux,
        const word& name
    );

    //- Interpolate field onto faces using scheme given by name in fvSchemes
    template<class Type>
    static tmp<GeometricField<Type, fvsPatchField, surfaceMesh>> interpolate
    (
        const GeometricField<Type, fvPatchField, volMesh>& tvf,
        const tmp<surfaceScalarField>& faceFlux,
        const word& name
    );

    //- Interpolate field onto faces using scheme given by name in fvSchemes
    template<class Type>
    static tmp<GeometricField<Type, fvsPatchField, surfaceMesh>> interpolate
    (
        const tmp<GeometricField<Type, fvPatchField, volMesh>>& tvf,
        const tmp<surfaceScalarField>& faceFlux,
        const word& name
    );


    //- Interpolate field onto faces using scheme given by Istream
    template<class Type>
    static tmp<GeometricField<Type, fvsPatchField, surfaceMesh>> interpolate
    (
        const GeometricField<Type, fvPatchField, volMesh>& tvf,
        Istream& schemeData
    );
*/
    //- Interpolate field onto faces using scheme given by name in fvSchemes
    template<class Type>
    static tmp<deviceGeometricField<Type, fvsPatchField, surfaceMesh>> interpolate
    (
        const deviceGeometricField<Type, fvPatchField, volMesh>& vf,
        const word& name
    );
/*
    //- Interpolate field onto faces using scheme given by name in fvSchemes
    template<class Type>
    static tmp<GeometricField<Type, fvsPatchField, surfaceMesh>> interpolate
    (
        const tmp<GeometricField<Type, fvPatchField, volMesh>>& tvf,
        const word& name
    );

*/
    //- Interpolate field onto faces using 'interpolate(\<name\>)'
    template<class Type>
    static tmp<deviceGeometricField<Type, fvsPatchField, surfaceMesh>> interpolate
    (
        const deviceGeometricField<Type, fvPatchField, volMesh>& vf
    );
/*
    //- Interpolate tmp field onto faces using 'interpolate(\<name\>)'
    template<class Type>
    static tmp<GeometricField<Type, fvsPatchField, surfaceMesh>> interpolate
    (
        const tmp<GeometricField<Type, fvPatchField, volMesh>>& tvf
    );


    //- Interpolate boundary field onto faces (simply a type conversion)
    template<class Type>
    static tmp<FieldField<fvsPatchField, Type>> interpolate
    (
        const FieldField<fvPatchField, Type>& fvpff
    );

    //- Interpolate boundary field onto faces (simply a type conversion)
    template<class Type>
    static tmp<FieldField<fvsPatchField, Type>> interpolate
    (
        const tmp<FieldField<fvPatchField, Type>>& tfvpff
    );

    //- Interpolate 'one' returning 'one'
    inline Foam::one interpolate(const Foam::one&)
    {
        return Foam::one{};
    }*/


    //- Interpolate field onto faces
    //  and 'dot' with given surfaceVectorField Sf
    template<class Type>
    static
    tmp
    <
        deviceGeometricField
        <
            typename innerProduct<vector, Type>::type,
            Foam::fvsPatchField, 
            Foam::surfaceMesh
        >
    > dotInterpolate
    (
        const Foam::deviceGeometricField<Foam::vector, fvsPatchField, surfaceMesh>& Sf,
        const deviceGeometricField<Type, fvPatchField, volMesh>& tvf
    );

    //- Interpolate tmp field onto faces
    //  and 'dot' with given surfaceVectorField Sf
    template<class Type>
    static
    tmp
    <
        deviceGeometricField
        <
            typename innerProduct<vector, Type>::type,
            Foam::fvsPatchField, 
            Foam::surfaceMesh
        >
    > dotInterpolate
    (
        const Foam::deviceGeometricField<Foam::vector, fvsPatchField, surfaceMesh>& Sf,
        const tmp<deviceGeometricField<Type, fvPatchField, volMesh>>& tvf
    );
}


// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

} // End namespace Foam

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

#ifdef NoRepository
    #include "deviceSurfaceInterpolate.C"
#endif

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

#endif

// ************************************************************************* //

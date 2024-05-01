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

\*---------------------------------------------------------------------------*/

#include "fvMesh.H"
#include "devicefvcDiv.H"
#include "devicefvcSurfaceIntegrate.H"
#include "deviceDivScheme.H"
// #include "convectionScheme.H"

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

namespace Foam
{

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

namespace devicefvc
{

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

template<class Type>
tmp<deviceGeometricField<Type, fvPatchField, volMesh>>
div
(
    const deviceGeometricField<Type, fvsPatchField, surfaceMesh>& ssf
)
{
    return tmp<deviceGeometricField<Type, fvPatchField, volMesh>>
    (
        new deviceGeometricField<Type, fvPatchField, volMesh>
        (
            "div("+ssf.name()+')',
            devicefvc::surfaceIntegrate(ssf)
        )
    );
}

template<class Type>
tmp<deviceGeometricField<Type, fvPatchField, volMesh>>
div
(
    const tmp<deviceGeometricField<Type, fvsPatchField, surfaceMesh>>& tssf
)
{
    tmp<deviceGeometricField<Type, fvPatchField, volMesh>> Div(devicefvc::div(tssf()));
    tssf.clear();
    return Div;
}

template<class Type>
tmp
<
    deviceGeometricField
    <
        typename innerProduct<vector, Type>::type,
        fvPatchField, 
        volMesh
    >
>
div
(
    const deviceGeometricField<Type, fvPatchField, volMesh>& vf,
    const word& name
)
{
    return fv::deviceDivScheme<Type>::New
    (
        vf.mesh().openFoamMesh(),
        vf.mesh().openFoamMesh().divScheme(name)
    ).ref().fvcDiv(vf);
}


template<class Type>
tmp
<
    deviceGeometricField
    <
        typename innerProduct<vector, Type>::type,
        fvPatchField, 
        volMesh
    >
>
div
(
    const tmp<deviceGeometricField<Type, fvPatchField, volMesh>>& tvvf,
    const word& name
)
{
    typedef typename innerProduct<vector, Type>::type DivType;
    tmp<deviceGeometricField<DivType, fvPatchField, volMesh>> Div
    (
        devicefvc::div(tvvf(), name)
    );
    tvvf.clear();
    return Div;
}

template<class Type>
tmp
<
    deviceGeometricField
    <
        typename innerProduct<vector, Type>::type,
        fvPatchField, 
        volMesh
    >
>
div
(
    const deviceGeometricField<Type, fvPatchField, volMesh>& vf
)
{
    return devicefvc::div(vf, "div("+vf.name()+')');
}


template<class Type>
tmp
<
    deviceGeometricField
    <
        typename innerProduct<vector, Type>::type,
        fvPatchField, 
        volMesh
    >
>
div
(
    const tmp<const deviceGeometricField<Type, fvPatchField, volMesh>>& tvvf
)
{
    typedef typename innerProduct<vector, Type>::type DivType;
    tmp<deviceGeometricField<DivType, fvPatchField, volMesh>> Div(devicefvc::div(tvvf()));
    tvvf.clear();
    return Div;
}


/* template<class Type>
tmp<GeometricField<Type, fvPatchField, volMesh>>
div
(
    const surfaceScalarField& flux,
    const GeometricField<Type, fvPatchField, volMesh>& vf,
    const word& name
)
{
    return fv::convectionScheme<Type>::New
    (
        vf.mesh(),
        flux,
        vf.mesh().divScheme(name)
    ).ref().fvcDiv(flux, vf);
}


template<class Type>
tmp<GeometricField<Type, fvPatchField, volMesh>>
div
(
    const tmp<surfaceScalarField>& tflux,
    const GeometricField<Type, fvPatchField, volMesh>& vf,
    const word& name
)
{
    tmp<GeometricField<Type, fvPatchField, volMesh>> Div
    (
        fvc::div(tflux(), vf, name)
    );
    tflux.clear();
    return Div;
}


template<class Type>
tmp<GeometricField<Type, fvPatchField, volMesh>>
div
(
    const surfaceScalarField& flux,
    const tmp<GeometricField<Type, fvPatchField, volMesh>>& tvf,
    const word& name
)
{
    tmp<GeometricField<Type, fvPatchField, volMesh>> Div
    (
        fvc::div(flux, tvf(), name)
    );
    tvf.clear();
    return Div;
}


template<class Type>
tmp<GeometricField<Type, fvPatchField, volMesh>>
div
(
    const tmp<surfaceScalarField>& tflux,
    const tmp<GeometricField<Type, fvPatchField, volMesh>>& tvf,
    const word& name
)
{
    tmp<GeometricField<Type, fvPatchField, volMesh>> Div
    (
        fvc::div(tflux(), tvf(), name)
    );
    tflux.clear();
    tvf.clear();
    return Div;
}


template<class Type>
tmp<GeometricField<Type, fvPatchField, volMesh>>
div
(
    const surfaceScalarField& flux,
    const GeometricField<Type, fvPatchField, volMesh>& vf
)
{
    return fvc::div
    (
        flux, vf, "div("+flux.name()+','+vf.name()+')'
    );
}


template<class Type>
tmp<GeometricField<Type, fvPatchField, volMesh>>
div
(
    const tmp<surfaceScalarField>& tflux,
    const GeometricField<Type, fvPatchField, volMesh>& vf
)
{
    tmp<GeometricField<Type, fvPatchField, volMesh>> Div
    (
        fvc::div(tflux(), vf)
    );
    tflux.clear();
    return Div;
}


template<class Type>
tmp<GeometricField<Type, fvPatchField, volMesh>>
div
(
    const surfaceScalarField& flux,
    const tmp<GeometricField<Type, fvPatchField, volMesh>>& tvf
)
{
    tmp<GeometricField<Type, fvPatchField, volMesh>> Div
    (
        fvc::div(flux, tvf())
    );
    tvf.clear();
    return Div;
}


template<class Type>
tmp<GeometricField<Type, fvPatchField, volMesh>>
div
(
    const tmp<surfaceScalarField>& tflux,
    const tmp<GeometricField<Type, fvPatchField, volMesh>>& tvf
)
{
    tmp<GeometricField<Type, fvPatchField, volMesh>> Div
    (
        fvc::div(tflux(), tvf())
    );
    tflux.clear();
    tvf.clear();
    return Div;
} */


// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

} // End namespace devicefvc

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

} // End namespace Foam

// ************************************************************************* //

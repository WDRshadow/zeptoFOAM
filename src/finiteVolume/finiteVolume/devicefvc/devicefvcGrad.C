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

#include "devicefvcGrad.H"
#include "fvcSurfaceIntegrate.H"
#include "fvMesh.H"
#include "deviceGaussGrad.H"

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

namespace Foam
{

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

namespace devicefvc
{

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

template <typename Type>
tmp
<
    deviceGeometricField
    <
        typename outerProduct<vector, Type>::type,
        fvPatchField, 
        volMesh
    >
>
grad
(
    const deviceGeometricField<Type, fvsPatchField, surfaceMesh>& ssf
)
{
    return fv::deviceGaussGrad<Type>::gradf(ssf, "grad(" + ssf.name() + ')');
}


template <typename Type>
tmp
<
    deviceGeometricField
    <
        typename outerProduct<vector,Type>::type,
        fvPatchField, 
        volMesh
    >
>
grad
(
    const tmp<deviceGeometricField<Type, fvsPatchField, surfaceMesh>>& tssf
)
{
    typedef typename outerProduct<vector, Type>::type GradType;
    tmp<deviceGeometricField<GradType, fvPatchField, volMesh>> Grad
    (
        devicefvc::grad(tssf())
    );
    tssf.clear();
    return Grad;
}


template <typename Type>
tmp
<
    deviceGeometricField
    <
        typename outerProduct<vector,Type>::type,
        fvPatchField, 
        volMesh
    >
>
grad
(
    const deviceGeometricField<Type, fvPatchField, volMesh>& vf,
    const word& name
)
{
    return fv::deviceGradScheme<Type>::New
    (
        vf.mesh().openFoamMesh(),
        vf.mesh().openFoamMesh().gradScheme(name)
    )().grad(vf, name);
}


template <typename Type>
tmp
<
    deviceGeometricField
    <
        typename outerProduct<vector,Type>::type,
        fvPatchField, 
        volMesh
    >
>
grad
(
    const tmp<deviceGeometricField<Type, fvPatchField, volMesh>>& tvf,
    const word& name
)
{
    tmp
    <
        deviceGeometricField
        <
            typename outerProduct<vector, Type>::type,
            fvPatchField, 
            volMesh
        >
    > tGrad
    (
        devicefvc::grad(tvf(), name)
    );
    tvf.clear();
    return tGrad;
}


template <typename Type>
tmp
<
    deviceGeometricField
    <
        typename outerProduct<vector,Type>::type,
        fvPatchField, 
        volMesh
    >
>
grad
(
    const deviceGeometricField<Type, fvPatchField, volMesh>& vf
)
{
    return devicefvc::grad(vf, "grad(" + vf.name() + ')');
}


template <typename Type>
tmp
<
    deviceGeometricField
    <
        typename outerProduct<vector,Type>::type,
        fvPatchField, 
        volMesh
    >
>
grad
(
    const tmp<deviceGeometricField<Type, fvPatchField, volMesh>>& tvf
)
{
    typedef typename outerProduct<vector, Type>::type GradType;
    tmp<deviceGeometricField<GradType, fvPatchField, volMesh>> Grad
    (
        devicefvc::grad(tvf())
    );
    tvf.clear();
    return Grad;
}


// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

} // End namespace devicefvc

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

} // End namespace Foam


// ************************************************************************* //

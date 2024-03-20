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
    deviceVolumeField
    <
        typename outerProduct<vector, Type>::type
    >
>
grad
(
    const deviceSurfaceField<deviceField, Type>& ssf
)
{
    return fv::deviceGaussGrad<deviceField, Type>::gradf(ssf, "grad(" + ssf.name() + ')');
}


template <typename Type>
tmp
<
    deviceVolumeField
    <
        typename outerProduct<vector,Type>::type
    >
>
grad
(
    const tmp<deviceSurfaceField<deviceField, Type>>& tssf
)
{
    typedef typename outerProduct<vector, Type>::type GradType;
    tmp<deviceVolumeField<GradType>> Grad
    (
        devicefvc::grad(tssf())
    );
    tssf.clear();
    return Grad;
}


template <typename Type>
tmp
<
    deviceVolumeField
    <
        typename outerProduct<vector,Type>::type
    >
>
grad
(
    const deviceVolumeField<Type>& vf,
    const word& name
)
{
    return fv::deviceGradScheme<deviceField, Type>::New
    (
        vf.mesh().openFoamMesh(),
        vf.mesh().openFoamMesh().gradScheme(name)
    )().grad(vf, name);
}


template <typename Type>
tmp
<
    deviceVolumeField
    <
        typename outerProduct<vector,Type>::type
    >
>
grad
(
    const tmp<deviceVolumeField<Type>>& tvf,
    const word& name
)
{
    tmp
    <
        deviceVolumeField
        <
            typename outerProduct<vector, Type>::type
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
    deviceVolumeField
    <
        typename outerProduct<vector,Type>::type
    >
>
grad
(
    const deviceVolumeField<Type>& vf
)
{
    return devicefvc::grad(vf, "grad(" + vf.name() + ')');
}


template <typename Type>
tmp
<
    deviceVolumeField
    <
        typename outerProduct<vector,Type>::type
    >
>
grad
(
    const tmp<deviceVolumeField<Type>>& tvf
)
{
    typedef typename outerProduct<vector, Type>::type GradType;
    tmp<deviceVolumeField<GradType>> Grad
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

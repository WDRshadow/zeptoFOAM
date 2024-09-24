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

\*---------------------------------------------------------------------------*/

#include "devicefvcSnGrad.H"
#include "deviceMesh.H"
#include "deviceSnGradScheme.H"

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

namespace Foam
{

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

namespace devicefvc
{

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

template<class Type>
tmp<deviceGeometricField<Type, fvsPatchField, surfaceMesh>>
snGrad
(
    const deviceGeometricField<Type, fvPatchField, volMesh>& vf,
    const word& name
)
{
    return fv::deviceSnGradScheme<Type>::New
    (
        vf.mesh().openFoamMesh(),
        vf.mesh().openFoamMesh().snGradScheme(name)
    )().snGrad(vf);
}


template<class Type>
tmp<deviceGeometricField<Type, fvsPatchField, surfaceMesh>>
snGrad
(
    const tmp<deviceGeometricField<Type, fvPatchField, volMesh>>& tvf,
    const word& name
)
{
    tmp<deviceGeometricField<Type, fvsPatchField, surfaceMesh>> SnGrad
    (
        devicefvc::snGrad(tvf(), name)
    );
    tvf.clear();
    return SnGrad;
}


template<class Type>
tmp<deviceGeometricField<Type, fvsPatchField, surfaceMesh>>
snGrad
(
    const deviceGeometricField<Type, fvPatchField, volMesh>& vf
)
{
    return devicefvc::snGrad(vf, "snGrad(" + vf.name() + ')');
}


template<class Type>
tmp<deviceGeometricField<Type, fvsPatchField, surfaceMesh>>
snGrad
(
    const tmp<deviceGeometricField<Type, fvPatchField, volMesh>>& tvf
)
{
    tmp<deviceGeometricField<Type, fvsPatchField, surfaceMesh>> SnGrad
    (
        devicefvc::snGrad(tvf())
    );
    tvf.clear();
    return SnGrad;
}

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

} // End namespace devicefvc

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

} // End namespace Foam

// ************************************************************************* //

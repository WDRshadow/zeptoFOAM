/*---------------------------------------------------------------------------*\
    Copyright (C) 2023-2024 CINECA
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

#include "devicefvcAverage.H"
#include "devicefvcSurfaceIntegrate.H"
#include "deviceMesh.H"
#include "deviceLinear.H"

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

namespace Foam
{

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

namespace devicefvc
{

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

template<class Type>
tmp<deviceGeometricField<Type, fvPatchField, volMesh>>
average
(
    const deviceGeometricField<Type, fvsPatchField, surfaceMesh>& ssf
)
{
    const deviceMesh& mesh = ssf.mesh();

    tmp<deviceGeometricField<Type, fvPatchField, volMesh>> taverage
    (
        new deviceGeometricField<Type, fvPatchField, volMesh>
        (
            "average("+ssf.name()+')',
            mesh
        )
    );
    deviceGeometricField<Type, fvPatchField, volMesh>& av = taverage.ref();

    av.internalField() =
    (
        surfaceSum(mesh.magSf()*ssf)().internalField()
       /surfaceSum(mesh.magSf())().internalField()
    );

    forAll(mesh.boundaryMesh(), patchi)
    {
        av.boundaryField()[patchi] = ssf.boundaryField()[patchi];
    }

    av.correctBoundaryConditions();

    return taverage;
}


template<class Type>
tmp<deviceGeometricField<Type, fvPatchField, volMesh>>
average
(
    const tmp<deviceGeometricField<Type, fvsPatchField, surfaceMesh>>& tssf
)
{
    tmp<deviceGeometricField<Type, fvPatchField, volMesh>> taverage
    (
        devicefvc::average(tssf())
    );
    tssf.clear();
    return taverage;
}


template<class Type>
tmp<deviceGeometricField<Type, fvPatchField, volMesh>>
average
(
    const deviceGeometricField<Type, fvPatchField, volMesh>& vtf
)
{
    return devicefvc::average(linearInterpolate(vtf));
}


template<class Type>
tmp<deviceGeometricField<Type, fvPatchField, volMesh>>
average
(
    const tmp<deviceGeometricField<Type, fvPatchField, volMesh>>& tvtf
)
{
    tmp<deviceGeometricField<Type, fvPatchField, volMesh>> taverage
    (
        devicefvc::average(tvtf())
    );
    tvtf.clear();
    return taverage;
}


// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

} // End namespace fvc

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

} // End namespace Foam

// ************************************************************************* //

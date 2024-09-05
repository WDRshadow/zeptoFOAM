/*---------------------------------------------------------------------------*\
-------------------------------------------------------------------------------
    Copyright (C) 2023-2024 CINECA
    Copyright (C) 2011-2016 OpenFOAM Foundation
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

#include "deviceGeometricField.H"
#include "volFields.H"
#include "surfaceFields.H"
#include "deviceFvMatrix.H"
#include "deviceLaplacianScheme.H"
#include "tmp.H"
#include "deviceField.H"

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

namespace Foam
{

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

namespace devicefvm
{

template<class Type, class GType>
tmp<deviceFvMatrix<Type>>
laplacian
(
    const deviceGeometricField<GType, fvPatchField, volMesh>& gamma,
    const deviceGeometricField<Type, fvPatchField, volMesh>& vf,
    const word& name
)
{
    return fv::deviceLaplacianScheme<Type, GType>::New
    (
        vf.mesh().openFoamMesh(),
        vf.mesh().openFoamMesh().laplacianScheme(name) // rename into vf.deviceMesh().mesh()
    ).ref().fvmLaplacian(gamma, vf);
}

template<class Type, class GType>
tmp<deviceFvMatrix<Type>>
laplacian
(
    const deviceGeometricField<GType, fvPatchField, volMesh>& gamma,
    const deviceGeometricField<Type, fvPatchField, volMesh>& vf
)
{
    return devicefvm::laplacian<Type, GType>
    (
        gamma,
        vf,
        "laplacian(" + gamma.name() + ',' + vf.name() + ')'
    );
}

template<class Type, class GType>
tmp<deviceFvMatrix<Type>>
laplacian
(
    const tmp<deviceGeometricField<GType, fvPatchField, volMesh>>& tgamma,
    const deviceGeometricField<Type, fvPatchField, volMesh>& vf
)
{
    tmp<deviceFvMatrix<Type>> Laplacian(devicefvm::laplacian(tgamma(), vf));
    tgamma.clear();
    return Laplacian;
}
}

}

// ************************************************************************* //



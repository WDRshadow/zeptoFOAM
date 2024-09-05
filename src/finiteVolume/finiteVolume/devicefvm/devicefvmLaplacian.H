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

InNamespace
    Foam::devicefvm

Description
    Calculate the matrix for the laplacian of the field on device.

SourceFiles
    devicefvmLaplacian.C

\*---------------------------------------------------------------------------*/

#ifndef devicefvmLaplacian_H
#define devicefvmLaplacian_H

#include "volFieldsFwd.H"
#include "surfaceFieldsFwd.H"
#include "deviceFvMatrix.H"
#include "zero.H"
#include "one.H"
#include "deviceField.H"

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

namespace Foam
{

/*---------------------------------------------------------------------------*\
                     Namespace devicefvm functions Declaration
\*---------------------------------------------------------------------------*/

namespace devicefvm
{
    template<class Type, class GType>
    tmp<deviceFvMatrix<Type>>
    laplacian
    (
        const deviceGeometricField<GType, fvPatchField, volMesh>& gamma,
        const deviceGeometricField<Type, fvPatchField, volMesh>& vf,
        const word& name
    );

    template<class Type, class GType>
    tmp<deviceFvMatrix<Type>>
    laplacian
    (
        const deviceGeometricField<GType, fvPatchField, volMesh>& gamma,
        const deviceGeometricField<Type, fvPatchField, volMesh>& vf
    );

    template<class Type, class GType>
    tmp<deviceFvMatrix<Type>>
    laplacian
    (
        const tmp<deviceGeometricField<GType, fvPatchField, volMesh>>& gamma,
        const deviceGeometricField<Type, fvPatchField, volMesh>& vf
    );
}

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

} // End namespace Foam

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

#ifdef NoRepository
    #include "devicefvmLaplacian.C"
#endif

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

#endif

// ************************************************************************* //


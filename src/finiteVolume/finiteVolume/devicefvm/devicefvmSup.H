/*---------------------------------------------------------------------------*\
  =========                 |
  \\      /  F ield         | OpenFOAM: The Open Source CFD Toolbox
   \\    /   O peration     |
    \\  /    A nd           | www.openfoam.com
     \\/     M anipulation  |
-------------------------------------------------------------------------------
    Copyright (C) 2011-2016 OpenFOAM Foundation
    Copyright (C) 2022 OpenCFD Ltd.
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
    Foam::devicefvm

Description
    Calculate the finiteVolume matrix for implicit and explicit sources.

SourceFiles
    devicefvmSup.C

\*---------------------------------------------------------------------------*/

#ifndef Foam_devicefvmSup_H
#define Foam_devicefvmSup_H

#include "deviceVolFieldsFwd.H"
#include "deviceFvMatrix.H"
// #include "zeroField.H"

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

namespace Foam
{

/*---------------------------------------------------------------------------*\
                          Namespace devicefvm Functions
\*---------------------------------------------------------------------------*/

namespace devicefvm
{
   // Explicit source

        //- A no-op source
        /* template<class Type>
        zeroField Su
        (
            const Foam::zero,
            const deviceGeometricField<Type, fvPatchField, volMesh>&
        ); */

        //- A uniform source (no-op for small values)
        template<class Type>
        tmp<deviceFvMatrix<Type>> Su
        (
            const Type& su,
            const deviceGeometricField<Type, fvPatchField, volMesh>&
        );

        template<class Type>
        tmp<deviceFvMatrix<Type>> Su
        (
            const deviceField<Type>& su,
            const deviceGeometricField<Type, fvPatchField, volMesh>&
        );

        template<class Type>
        tmp<deviceFvMatrix<Type>> Su
        (
            const tmp<deviceField<Type>>&,
            const deviceGeometricField<Type, fvPatchField, volMesh>&
        );

        template<class Type>
        tmp<deviceFvMatrix<Type>> Su
        (
            const tmp<deviceGeometricField<Type, fvPatchField, volMesh>>&,
            const deviceGeometricField<Type, fvPatchField, volMesh>&
        );


    // Implicit source

        //- A no-op source
        /* template<class Type>
        zeroField Sp
        (
            const Foam::zero,
            const deviceGeometricField<Type, fvPatchField, volMesh>&
        ); */

        //- A uniform source (no-op for small values)
        template<class Type>
        tmp<deviceFvMatrix<Type>> Sp
        (
            const scalar& sp,
            const deviceGeometricField<Type, fvPatchField, volMesh>&
        );

        template<class Type>
        tmp<deviceFvMatrix<Type>> Sp
        (
            const deviceField<scalar>& sp,
            const deviceGeometricField<Type, fvPatchField, volMesh>&
        );

        template<class Type>
        tmp<deviceFvMatrix<Type>> Sp
        (
            const tmp<deviceField<scalar>>&,
            const deviceGeometricField<Type, fvPatchField, volMesh>&
        );

        template<class Type>
        tmp<deviceFvMatrix<Type>> Sp
        (
            const tmp<volScalarField>&,
            const deviceGeometricField<Type, fvPatchField, volMesh>&
        );


    // Implicit/Explicit source depending on sign of coefficient

        //- A no-op source
        /* template<class Type>
        zeroField SuSp
        (
            const Foam::zero,
            const deviceGeometricField<Type, fvPatchField, volMesh>&
        ); */

        //- A uniform source (no-op for small values)
        template<class Type>
        tmp<deviceFvMatrix<Type>> SuSp
        (
            const scalar& susp,
            const deviceGeometricField<Type, fvPatchField, volMesh>&
        );

        template<class Type>
        tmp<deviceFvMatrix<Type>> SuSp
        (
            const deviceField<scalar>& susp,
            const deviceGeometricField<Type, fvPatchField, volMesh>&
        );

        template<class Type>
        tmp<deviceFvMatrix<Type>> SuSp
        (
            const tmp<deviceField<scalar>>&,
            const deviceGeometricField<Type, fvPatchField, volMesh>&
        );

        template<class Type>
        tmp<deviceFvMatrix<Type>> SuSp
        (
            const tmp<volScalarField>&,
            const deviceGeometricField<Type, fvPatchField, volMesh>&
        );
}


// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

} // End namespace Foam

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

#ifdef NoRepository
    #include "devicefvmSup.C"
#endif

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

#endif

// ************************************************************************* //


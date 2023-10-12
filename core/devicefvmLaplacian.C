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

#include "cpuMemoryPool.H"
#ifdef have_cuda
#include "cudaMemoryPool.H"
#endif
#include "deviceVolumeField.H"
#include "volFields.H"
#include "surfaceFields.H"
#include "deviceFvMatrix.H"
#include "deviceLaplacianScheme.H"
// #ifdef have_cuda
// #include "cudaField.H"
// #endif
// #include "cpuField.H"
#include "deviceField.H"

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

namespace Foam
{

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

namespace devicefvm
{

template<class Type, class GType, template<class> class deviceField>
tmp<deviceFvMatrix<Type>>
laplacian
(
    const GeometricField<GType, fvPatchField, volMesh>& gamma,
    const GeometricField<Type, fvPatchField, volMesh>& vf,
    const deviceVolumeField<deviceField, GType>& gamma2,
    const deviceVolumeField<deviceField, Type>& vf2,
    const word& name
)
{
    return fv::deviceLaplacianScheme<Type, GType>::New
    (
        vf.mesh(),
        vf.mesh().laplacianScheme(name)
    ).ref().fvmLaplacian(gamma, vf);
}

template<class Type, class GType, template<class> class deviceField>
tmp<deviceFvMatrix<Type>>
laplacian
(
    const GeometricField<GType, fvPatchField, volMesh>& gamma,
    const GeometricField<Type, fvPatchField, volMesh>& vf,
    const deviceVolumeField<deviceField, GType>& gamma2,
    const deviceVolumeField<deviceField, Type>& vf2
)
{
    return devicefvm::laplacian<Type, GType, deviceField>
    (
        gamma,
        vf,
        gamma2,
        vf2,
        "laplacian(" + gamma.name() + ',' + vf.name() + ')'
    );
}

}

}

// * * * * * * * * * * * *  Explicit Instantation  * * * * * * * * * * * * * //
// template Foam::tmp<Foam::deviceFvMatrix<Foam::scalar>> Foam::devicefvm::laplacian<Foam::scalar, Foam::scalar, Foam::cpuMemoryPool>
// (
//     const GeometricField<Foam::scalar, Foam::fvPatchField, Foam::volMesh>& gamma,
//     const GeometricField<Foam::scalar, Foam::fvPatchField, Foam::volMesh>& vf,
//     const deviceVolumeField<Foam::deviceField, Foam::scalar>& gamma2,
//     const deviceVolumeField<Foam::deviceField, Foam::scalar>& vf2,
//     const word& name
// );

// template Foam::tmp<Foam::deviceFvMatrix<Foam::scalar>> Foam::devicefvm::laplacian<Foam::scalar, Foam::scalar, Foam::cpuMemoryPool>
// (
//     const GeometricField<Foam::scalar, Foam::fvPatchField, Foam::volMesh>& gamma,
//     const GeometricField<Foam::scalar, Foam::fvPatchField, Foam::volMesh>& vf,
//     const deviceVolumeField<Foam::deviceField, Foam::scalar>& gamma2,
//     const deviceVolumeField<Foam::deviceField, Foam::scalar>& vf2
// );

// #ifdef have_cuda
// template Foam::tmp<Foam::deviceFvMatrix<Foam::scalar>> Foam::devicefvm::laplacian<Foam::scalar, Foam::scalar, Foam::cudaMemoryPool>
// (
//     const GeometricField<Foam::scalar, Foam::fvPatchField, Foam::volMesh>& gamma,
//     const GeometricField<Foam::scalar, Foam::fvPatchField, Foam::volMesh>& vf,
//     const deviceVolumeField<Foam::deviceField, Foam::scalar>& gamma2,
//     const deviceVolumeField<Foam::deviceField, Foam::scalar>& vf2,
//     const word& name
// );

// template Foam::tmp<Foam::deviceFvMatrix<Foam::scalar>> Foam::devicefvm::laplacian<Foam::scalar, Foam::scalar, Foam::cudaMemoryPool>
// (
//     const GeometricField<Foam::scalar, Foam::fvPatchField, Foam::volMesh>& gamma,
//     const GeometricField<Foam::scalar, Foam::fvPatchField, Foam::volMesh>& vf,
//     const deviceVolumeField<Foam::deviceField, Foam::scalar>& gamma2,
//     const deviceVolumeField<Foam::deviceField, Foam::scalar>& vf2
// );
// #endif

template Foam::tmp<Foam::deviceFvMatrix<Foam::scalar>> Foam::devicefvm::laplacian<Foam::scalar, Foam::scalar, Foam::deviceField>
(
    const GeometricField<Foam::scalar, Foam::fvPatchField, Foam::volMesh>& gamma,
    const GeometricField<Foam::scalar, Foam::fvPatchField, Foam::volMesh>& vf,
    const deviceVolumeField<Foam::deviceField, Foam::scalar>& gamma2,
    const deviceVolumeField<Foam::deviceField, Foam::scalar>& vf2,
    const word& name
);

template Foam::tmp<Foam::deviceFvMatrix<Foam::scalar>> Foam::devicefvm::laplacian<Foam::scalar, Foam::scalar, Foam::deviceField>
(
    const GeometricField<Foam::scalar, Foam::fvPatchField, Foam::volMesh>& gamma,
    const GeometricField<Foam::scalar, Foam::fvPatchField, Foam::volMesh>& vf,
    const deviceVolumeField<Foam::deviceField, Foam::scalar>& gamma2,
    const deviceVolumeField<Foam::deviceField, Foam::scalar>& vf2
);


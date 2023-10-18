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

#include "deviceVolumeField.H"
#include "volFields.H"
#include "surfaceFields.H"
#include "deviceFvMatrix.H"
#include "deviceLaplacianScheme.H"
#ifdef have_cuda
#include "cudaField.H"
#endif
#include "cpuField.H"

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

#define devicefvmLaplacianArgs(Type, GType, deviceField)                   \
    const GeometricField<GType, Foam::fvPatchField, Foam::volMesh>& gamma, \
    const GeometricField<Type, Foam::fvPatchField, Foam::volMesh>& vf,     \
    const deviceVolumeField<deviceField, GType>& gamma2,                   \
    const deviceVolumeField<deviceField, Type>& vf2                        \

#define makeDevicefvmLaplacian(Type, GType, deviceField)                                                \
    template Foam::tmp<Foam::deviceFvMatrix<Type>> Foam::devicefvm::laplacian<Type, GType, deviceField> \
    (                                                                                                   \
        devicefvmLaplacianArgs(Type, GType, Foam::cpuField),                                            \
        const word& name                                                                                \
    );                                                                                                  \
    template Foam::tmp<Foam::deviceFvMatrix<Type>> Foam::devicefvm::laplacian<Type, GType, deviceField> \
    (                                                                                                   \
        devicefvmLaplacianArgs(Type, GType, Foam::cpuField)                                             \
    );                                                                                                  \

makeDevicefvmLaplacian(Foam::scalar, Foam::scalar, Foam::cpuField)
#ifdef have_cuda
makeDevicefvmLaplacian(Foam::scalar, Foam::scalar, Foam::cudaField)
#endif

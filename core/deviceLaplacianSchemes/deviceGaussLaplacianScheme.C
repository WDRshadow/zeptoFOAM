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

#include "deviceGaussLaplacianScheme.H"
#include "surfaceInterpolate.H"
#include "fvcDiv.H"
#include "fvcGrad.H"
#include "deviceFvMatrix.H"
#include "fvMatrices.H"
#include "kernels.H"
#ifdef have_cuda
#include "cudaField.H"
#include "cudaGaussLaplacianSchemes.cuh"
#else
#include "cpuField.H"
#include "cpuGaussLaplacianSchemes.H"
#endif

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

namespace Foam
{

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

namespace fv
{

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

/*template<template<class> class deviceField, class Type, class GType>
tmp<deviceFvMatrix<deviceField, Type>> deviceGaussLaplacianScheme<deviceField, Type, GType>::fvmLaplacian
(
    deviceSurfaceField<deviceField, GType> const& gamma,
    deviceVolumeField<deviceField, Type> const& vf
)
{
}*/


template<template<class> class deviceField, class Type, class GType>
tmp<deviceFvMatrix<deviceField, Type>>
deviceGaussLaplacianScheme<deviceField, Type, GType>::fvmLaplacian
(
    const deviceSurfaceField<deviceField, GType>& gamma,
    const deviceVolumeField<deviceField, Type>&  vf
)
{
    Info << "deviceGaussLaplacianScheme<deviceField, Type, GType>::fvmLaplacian" << nl;

    const fvMesh& mesh = this->mesh();

    tmp<deviceFvMatrix<deviceField, Type>> tfvm
    (
        new deviceFvMatrix<deviceField, Type>
        (
            vf,
            dimensionSet(0, 0, -2, 0, 0)
        )
    );
    deviceFvMatrix<deviceField, Type>& fvm = tfvm.ref();

    // TODO: missing correction
    kernels::fvmLaplacianUncorrected_internalCells
    (
        vf.mesh().nInternalFaces(),
        vf.mesh().ownersId().cdata(),
        vf.mesh().neighsId().cdata(),
        gamma.internalField().cdata(),
        vf.mesh().faceSurfArea().cdata(),
        vf.mesh().deltaCoeffs().internalField().cdata(),
        fvm.diag().data(),
        fvm.lower().data(),
        fvm.upper().data()
    );

    const label nComps = sizeof(Type)/sizeof(scalar);
    const label numPatches = vf.mesh().boundaryMesh().size();
    for (label patchi = 0; patchi<numPatches; ++patchi)
    {
	// template only on Type, missing GType
        kernels::fvmLaplacianUncorrected_boundaryCells<nComps>
        (
            vf.mesh().boundaryMesh()[patchi].begin(),
            vf.mesh().boundaryMesh()[patchi].end(),
            vf.mesh().ownersId().cdata(),
            gamma.boundaryField()[patchi].cdata(),
            vf.mesh().faceSurfArea().cdata(),
            vf.mesh().deltaCoeffs().boundaryField()[patchi].cdata(),
            (const double*) vf.boundaryField()[patchi].gradientInternalCoeffs().cref().cdata(),
            (const double*) vf.boundaryField()[patchi].gradientBoundaryCoeffs().cref().cdata(),
            fvm.diag().data(),
            (double*) fvm.source().data()
	);
    }

    return tfvm;
}

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

} // End namespace fv

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

} // End namespace Foam

// * * * * * * * * * * * *  Explicit Instantation  * * * * * * * * * * * * * //

#ifdef have_cuda
template class Foam::fv::deviceGaussLaplacianScheme<Foam::cudaField, Foam::scalar, Foam::scalar>;
template class Foam::fv::deviceGaussLaplacianScheme<Foam::cudaField, Foam::vector, Foam::scalar>;
#else
template class Foam::fv::deviceGaussLaplacianScheme<Foam::cpuField, Foam::scalar, Foam::scalar>;
template class Foam::fv::deviceGaussLaplacianScheme<Foam::cpuField, Foam::vector, Foam::scalar>;
#endif

// ************************************************************************* //

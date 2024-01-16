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
#include "deviceSurfaceInterpolate.H"
#include "deviceFvMatrix.H"
#include "devicefvcDiv.H"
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
    Info << "Foam::fv::deviceGaussLaplacianScheme<deviceField, Type, GType>::fvmLaplacian" << nl;

    // const fvMesh& mesh = this->mesh();

    tmp<deviceFvMatrix<deviceField, Type>> tfvm
    (
        new deviceFvMatrix<deviceField, Type>
        (
            vf
        )
    );
    deviceFvMatrix<deviceField, Type>& fvm = tfvm.ref();

    kernels::fvmLaplacianUncorrectedInternal
    (
        vf.mesh().nInternalFaces(),
        vf.mesh().owner().cdata(),
        vf.mesh().neighbour().cdata(),
        gamma.internalField().cdata(),
        vf.mesh().magSf().cdata(),
        vf.mesh().deltaCoeffs().internalField().cdata(),
        fvm.diag().data(),
        fvm.upper().data()
    );
    deviceSynchronize();

    const label numPatches = vf.mesh().boundaryMesh().size();
    for (label patchi = 0; patchi<numPatches; ++patchi)
    {
        // template only on Type, missing GType
        kernels::fvmLaplacianUncorrectedBoundary<pTraits<Type>::nComponents>
        (
            vf.mesh().boundaryMesh()[patchi].begin(),
            vf.mesh().boundaryMesh()[patchi].end(),
            vf.mesh().owner().cdata(),
            gamma.boundaryField()[patchi].cdata(),
            vf.mesh().magSf().cdata(),
            vf.mesh().deltaCoeffs().boundaryField()[patchi].cdata(),
            reinterpret_cast<const double*>(vf.boundaryField()[patchi].gradientInternalCoeffs().cref().cdata()),
            reinterpret_cast<const double*>(vf.boundaryField()[patchi].gradientBoundaryCoeffs().cref().cdata()),
            reinterpret_cast<double*>(fvm.internalCoeffs()[patchi].data()),
            fvm.diag().data(),
            reinterpret_cast<double*>(fvm.source().data())
        );
    }
    deviceSynchronize();

    if (this->tsnGradScheme_().corrected())
    {
	devicefvc::div(devicefvc::dotInterpolate<deviceField, Type>(vf.mesh().Sf(), vf));
        Info << "Missing correction implementation" << nl;
    }

    return tfvm;
}

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

} // End namespace fv

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

} // End namespace Foam


// ************************************************************************* //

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

#include "deviceGaussConvectionScheme.H"
#include "devicefvcSurfaceIntegrate.H"
#include "deviceFvMatrix.H"

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

namespace Foam
{

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

namespace fv
{

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

template<template<class> class deviceField, class Type>
tmp<deviceFvMatrix<deviceField, Type>>
deviceGaussConvectionScheme<deviceField, Type>::fvmDiv
(
    const deviceSurfaceField<deviceField, scalar>& faceFlux,
    const deviceVolumeField<deviceField, Type>& vf
) const
{
    const label nIntFaces = vf.mesh().nInternalFaces();
    const label numPatches = vf.mesh().boundaryMesh().size();
    const deviceField<label> owner = vf.mesh().owner();
    const deviceField<label> neighbour = vf.mesh().neighbour();

    tmp<deviceSurfaceField<deviceField, scalar>> tweights = tinterpScheme_().weights(vf);
    const deviceSurfaceField<deviceField, scalar>& weights = tweights();
    const deviceField<scalar>& iweights = weights.internalField();
    const deviceField<scalar>& ifaceFlux = faceFlux.internalField();

    tmp<deviceFvMatrix<deviceField, Type>> tfvm
    (
        new deviceFvMatrix<deviceField, Type>
        (
            vf
        )
    );
    deviceFvMatrix<deviceField, Type>& fvm = tfvm.ref();

    deviceField<scalar>& diag = fvm.diag();
    deviceField<scalar>& upper = fvm.upper();
    deviceField<scalar>& lower = fvm.lower();
    //deviceField<Type>& source = fvm.source();

    for(label facei=0; facei<nIntFaces; ++facei)
    {
        lower[facei] = -iweights[facei] * ifaceFlux[facei];
        upper[facei] = lower[facei] + ifaceFlux[facei];
        diag[owner[facei]]    -= lower[facei];
        diag[neighbour[facei]] -= upper[facei];
    }

    for (label patchi = 0; patchi<numPatches; ++patchi)
    {
        const label beginFace = vf.mesh().boundaryMesh()[patchi].begin();
        const label endFace = vf.mesh().boundaryMesh()[patchi].end();
        deviceField<Type>& internalCoeffs = fvm.internalCoeffs()[patchi];
        deviceField<Type>& boundaryCoeffs = fvm.boundaryCoeffs()[patchi];
        const deviceField<Type>& bvf = vf.boundaryField()[patchi];
        const deviceField<scalar>& bfaceFlux = faceFlux.boundaryField()[patchi];
        const deviceField<scalar>& bweights = weights.boundaryField()[patchi];

        tmp<deviceField<Type>> tvalueInternalCoeffs = vf.boundaryField()[patchi].valueInternalCoeffs(bweights);
        const deviceField<Type>& valueInternalCoeffs = tvalueInternalCoeffs.cref();
        tmp<deviceField<Type>> tvalueBoundaryCoeffs = vf.boundaryField()[patchi].valueBoundaryCoeffs(bweights);
        const deviceField<Type>& valueBoundaryCoeffs = tvalueBoundaryCoeffs.cref();

        for(int facei=beginFace; facei<endFace; ++facei)
        {
            label iLocFace = facei - beginFace;
            internalCoeffs[iLocFace] = bfaceFlux[iLocFace] * valueInternalCoeffs[iLocFace];
//            source[owner[facei]] -= bfaceFlux[iLocFace] * valueBoundaryCoeffs[iLocFace];
            boundaryCoeffs[iLocFace] -= bfaceFlux[iLocFace] * valueBoundaryCoeffs[iLocFace];
        }
    }

    if (tinterpScheme_().corrected())
    {
        // fvm += fvc::surfaceIntegrate(faceFlux*tinterpScheme_().correction(vf));
    }

    return tfvm;
}


// * * * * * * * * * * * *  Explicit instantiations * * * * * * * * * * * *  //

#define makefvmGaussDiv(Type)                                               \
template tmp<deviceFvMatrix<cpuField, Type>>                                \
deviceGaussConvectionScheme<cpuField, Type>::fvmDiv                      \
(                                                                           \
    const deviceSurfaceField<cpuField, scalar>& faceFlux,                \
    const deviceVolumeField<cpuField, Type>& vf                          \
) const;

makefvmGaussDiv(scalar)
makefvmGaussDiv(vector)
makefvmGaussDiv(tensor)


// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

} // End namespace fv

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

} // End namespace Foam

// ************************************************************************* //

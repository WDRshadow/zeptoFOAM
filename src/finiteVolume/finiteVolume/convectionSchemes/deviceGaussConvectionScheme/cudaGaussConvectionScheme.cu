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
#include "kernels.H"
#include "cudaField.H"
#include "global.cuh"


// * * * * * * * * * * * * * * * * CUDA Kernels  * * * * * * * * * * * * * * //

__global__
void cudaFvmGaussDivInternal
(
    const int            nInternalFaces,
    const int *    const owner,
    const int *    const neighbour,
    const double * const weights,
    const double * const faceFlux,
          double * const diag,
          double * const lower,
                 double * const upper
)
{
    int facei = blockIdx.x * blockDim.x + threadIdx.x;
    if (facei < nInternalFaces)
    {
        lower[facei] = -weights[facei] * faceFlux[facei];
        upper[facei] = lower[facei] + faceFlux[facei];
        atomicAdd(&diag[owner[facei]], -lower[facei]);
        atomicAdd(&diag[neighbour[facei]], -upper[facei]);
    }
}

template <int nComps>
__global__
void cudaFvmGaussDivBoundary
(
    const int            beginFace,
    const int            endFace,
    const int *    const owner,
    const double * const faceFlux,
    const double * const valueInternalCoeffs,
    const double * const valueBoundaryCoeffs,
          double * const internalCoeffs,
          double * const boundaryCoeffs
//          double * const source
)
{
    int iLocFace = blockIdx.x * blockDim.x + threadIdx.x;
    int facei = beginFace + iLocFace;
    if (facei < endFace)
    {
        for(int iComp=0; iComp<nComps; ++iComp)
        {
            internalCoeffs[iComp + iLocFace*nComps] = faceFlux[iLocFace] * valueInternalCoeffs[iComp + iLocFace*nComps];
//            atomicAdd(&source[iComp + owner[facei]*nComps], -faceFlux[iLocFace] * valueBoundaryCoeffs[iComp + iLocFace*nComps]);
            atomicAdd(&boundaryCoeffs[iComp + owner[facei]*nComps], -faceFlux[iLocFace] * valueBoundaryCoeffs[iComp + iLocFace*nComps]);
        }
    }
}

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

    int numBlocks = (nIntFaces + NUM_THREADS_PER_BLOCK - 1) / NUM_THREADS_PER_BLOCK;
    cudaFvmGaussDivInternal<<<numBlocks, NUM_THREADS_PER_BLOCK>>>
    (
        nIntFaces,
        owner.cdata(),
        neighbour.cdata(),
        iweights.cdata(),
        ifaceFlux.cdata(),
        diag.data(),
        lower.data(),
        upper.data()
    );
    CHECK_LAST_CUDA_ERROR();
    // deviceSynchronize();

    const label nComps = pTraits<Type>::nComponents;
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

        const label nPatchFaces = vf.mesh().boundaryMesh()[patchi].size();
        if (nPatchFaces)
        {
            int numBlocks = (nPatchFaces + NUM_THREADS_PER_BLOCK - 1) / NUM_THREADS_PER_BLOCK;
            cudaFvmGaussDivBoundary<nComps><<<numBlocks, NUM_THREADS_PER_BLOCK>>>
            (
                beginFace,
                endFace,
                owner.cdata(),
                bfaceFlux.cdata(),
                reinterpret_cast<const double*>(valueInternalCoeffs.cdata()),
                reinterpret_cast<const double*>(valueBoundaryCoeffs.cdata()),
                reinterpret_cast<double*>(internalCoeffs.data()),
                reinterpret_cast<double*>(boundaryCoeffs.data())
               // reinterpret_cast<double*>(source.data())
            );
            CHECK_LAST_CUDA_ERROR();
        }
    }
    deviceSynchronize();

    if (tinterpScheme_().corrected())
    {
        // fvm += fvc::surfaceIntegrate(faceFlux*tinterpScheme_().correction(vf));
    }

    return tfvm;
}


// * * * * * * * * * * * *  Explicit instantiations * * * * * * * * * * * *  //

#define makefvmGaussDiv(Type)                                               \
template tmp<deviceFvMatrix<cudaField, Type>>                               \
deviceGaussConvectionScheme<cudaField, Type>::fvmDiv                        \
(                                                                           \
    const deviceSurfaceField<cudaField, scalar>& faceFlux,                  \
    const deviceVolumeField<cudaField, Type>& vf                            \
) const;

makefvmGaussDiv(scalar)
makefvmGaussDiv(vector)
makefvmGaussDiv(tensor)

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

} // End namespace fv

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

} // End namespace Foam

// ************************************************************************* //

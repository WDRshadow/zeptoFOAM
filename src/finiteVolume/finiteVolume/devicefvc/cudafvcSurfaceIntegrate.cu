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

#include "global.cuh"
#include "kernels.H"
#include "devicefvcSurfaceIntegrate.H"
#include "fvMesh.H"
#include "extrapolatedCalculatedFvPatchFields.H"

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

namespace Foam
{

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

namespace devicefvc
{

template <int nComps>
__global__
void cudaFvcSurfaceIntegrateInternal
(
    const int            nInternalFaces,
    const int *    const owner,
    const int *    const neighbour,
          double * const ivf,
    const double * const issf
)
{
    int facei = blockIdx.x * blockDim.x + threadIdx.x;
    if (facei < nInternalFaces)
    {
        // Get the indices of the previous and the next cell
        int own = owner[facei];
        int nei = neighbour[facei];

        for (int iComp=0; iComp<nComps; ++iComp)
        {
            atomicAdd(&ivf[iComp + own*nComps],  issf[iComp + facei*nComps]);
            atomicAdd(&ivf[iComp + nei*nComps], -issf[iComp + facei*nComps]);
        }
    }

    return;
}

template <int nComps>
__global__
void cudaFvcSurfaceIntegrateBoundary
(
    const int            beginFace,
    const int            endFace,
    const int *    const owner,
          double * const ivf,
    const double * const bssf
)
{
    int nFaces = endFace - beginFace;
    int locFacei = blockIdx.x * blockDim.x + threadIdx.x;
    int facei = beginFace + locFacei;
    if (locFacei < nFaces)
    {
        // Get the indices of the previous and the next cell
        int own = owner[facei];

        for (int iComp=0; iComp<nComps; ++iComp)
        {
            atomicAdd(&ivf[iComp + own*nComps],  bssf[iComp + locFacei*nComps]);
        }
    }

    return;
}


// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

template<template<class> class deviceField, class Type>
void surfaceIntegrate
(
    deviceVolumeField<deviceField, Type>& vf,
    const deviceSurfaceField<deviceField, Type>& ssf
)
{
    const label nComps = pTraits<Type>::nComponents;
    int numBlocks = (vf.mesh().nInternalFaces() + NUM_THREADS_PER_BLOCK - 1) / NUM_THREADS_PER_BLOCK;
    cudaFvcSurfaceIntegrateInternal<nComps><<<numBlocks, NUM_THREADS_PER_BLOCK>>>
    (
        vf.mesh().nInternalFaces(),
        vf.mesh().owner().cdata(),
        vf.mesh().neighbour().cdata(),
        reinterpret_cast<double*>(vf.internalField().data()),
        reinterpret_cast<const double*>(ssf.internalField().cdata())
    );
    CHECK_LAST_CUDA_ERROR();
    // deviceSynchronize();

    const label numPatches = vf.mesh().boundaryMesh().size();
    for (label patchi = 0; patchi<numPatches; ++patchi)
    {
        const label beginFace = vf.mesh().boundaryMesh()[patchi].begin();
        const label endFace = vf.mesh().boundaryMesh()[patchi].end();
        numBlocks = (endFace - beginFace + NUM_THREADS_PER_BLOCK) / NUM_THREADS_PER_BLOCK;

        cudaFvcSurfaceIntegrateBoundary<nComps><<<numBlocks, NUM_THREADS_PER_BLOCK>>>
        (
            beginFace,
            endFace,
            vf.mesh().owner().cdata(),
            reinterpret_cast<double*>(vf.internalField().data()),
            reinterpret_cast<const double*>(ssf.boundaryField()[patchi].cdata())
        );
        CHECK_LAST_CUDA_ERROR();
    }
    deviceSynchronize();

    // We use V() instead of Vsc()
    vf /= vf.mesh().V();
}


// * * * * * * * * * * * *  Explicit instantiations * * * * * * * * * * * *  //

#define makedevicefvcSurfaceIntegrate(Type)                             \
template void                                                           \
surfaceIntegrate                                                        \
(                                                                       \
    deviceVolumeField<cudaField, Type>& vf,                              \
    const deviceSurfaceField<cudaField, Type>& ssf                       \
);

makedevicefvcSurfaceIntegrate(scalar)
makedevicefvcSurfaceIntegrate(vector)
makedevicefvcSurfaceIntegrate(tensor)


// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

} // End namespace devicefvc

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

} // End namespace Foam

// ************************************************************************* //

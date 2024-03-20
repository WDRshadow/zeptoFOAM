/*---------------------------------------------------------------------------*\
  =========                 |
  \\      /  F ield         | OpenFOAM: The Open Source CFD Toolbox
   \\    /   O peration     |
    \\  /    A nd           | www.openfoam.com
     \\/     M anipulation  |
-------------------------------------------------------------------------------
    Copyright (C) 2011-2017 OpenFOAM Foundation
    Copyright (C) 2016-2022 OpenCFD Ltd.
    Copyright (C) 2022-2023 Cineca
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

#include "kernels.H"
#include "deviceField.H"
#include "deviceFvMatrix.H"
#include "global.cuh"

// * * * * * * * * * * * * * * * * CUDA Kernels  * * * * * * * * * * * * * * //

template<int nComps>
__global__
void cudaSetReference
(
    const int celli,
    const double * value,
          double * const source,
          double * const diag
)
{
    for (int iComp=0; iComp<nComps; ++iComp)
    {
        source[iComp + celli*nComps] += diag[celli]*value[iComp];
    }
    diag[celli] += diag[celli];
}

__global__
void cudaAddBoundaryDiagToInternalField
(
    const int beginFace,
    const int endFace,
    const int * const owner,
    const double * const internalCoeffs,
          double * const diag
)
{
    int iLocFace = blockIdx.x * blockDim.x + threadIdx.x;
    int facei = beginFace + iLocFace;
    if (facei < endFace)
    {
        atomicAdd(&diag[owner[facei]], internalCoeffs[iLocFace]);
    }
}

template<int nComps>
__global__
void cudaAddCmptAvBoundaryDiagToInternalField
(
    const int beginFace,
    const int endFace,
    const int * const owner,
    const double * const internalCoeffs,
          double * const diag
)
{
    int iLocFace = blockIdx.x * blockDim.x + threadIdx.x;
    int facei = beginFace + iLocFace;
    if (facei < endFace)
    {
        double cmptAv = 0.;
        for(int iComp=0; iComp<nComps; ++iComp)
        {
            cmptAv += internalCoeffs[iComp + iLocFace*nComps];
        }
        cmptAv /= nComps;
        atomicAdd(&diag[owner[facei]], cmptAv);
    }
}

template <int nComps>
__global__
void cudaAddToSource
(
    const int beginFace,
    const int endFace,
    const int * const owner,
    const double * const pbc,
          double * const source
)
{
    int iLocFace = blockIdx.x * blockDim.x + threadIdx.x;
    int facei = beginFace + iLocFace;
    if (facei < endFace)
    {
        for(int cmpt=0; cmpt < nComps; ++cmpt)
        {
            atomicAdd(&source[cmpt + owner[facei]*nComps], pbc[cmpt + iLocFace*nComps]);
        }
    }
}

template <int nComps>
__global__
void cudaCoupledAddToSource
(
    const int beginFace,
    const int endFace,
    const int * const owner,
    const double * const pbc,
    const double * const pnf,
          double * const source
)
{
    int iLocFace = blockIdx.x * blockDim.x + threadIdx.x;
    int facei = beginFace + iLocFace;
    if (facei < endFace)
    {
        for(int cmpt=0; cmpt < nComps; ++cmpt)
        {
            atomicAdd(&source[cmpt + owner[facei]*nComps],
                             pnf[cmpt+iLocFace*nComps]*pbc[cmpt + iLocFace*nComps]);
        }
    }
}

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

namespace Foam
{
// * * * * * * * * * * * *  Public Member Functions * * * * * * * * * * * *  //

template<template<class> class deviceField, class Type>
void Foam::deviceFvMatrix<deviceField, Type>::setReference
(
    const label celli,
    const Type& value,
    const bool forceReference
)
{
    if ((forceReference || true /*psi_.needReference()*/) && celli >= 0)
    {
        deviceField<Type> dValue(1);
        dValue.copyIn(&value);

        const label nComps = pTraits<Type>::nComponents;

        // serial execution on the device
        cudaSetReference<nComps><<<1, 1>>>
        (
            celli,
            reinterpret_cast<const double*>(dValue.cdata()),
            reinterpret_cast<double *>(this->source().data()),
            this->diag().data()
        );
        CHECK_LAST_CUDA_ERROR();
        deviceSynchronize();
    }
}

template<template<class> class deviceField, class Type>
void Foam::deviceFvMatrix<deviceField, Type>::addBoundaryDiag
(
    deviceField<scalar>& diag,
    const direction cmpt
) const
{
    for(label patchi=0; patchi<psi_.mesh().boundaryMesh().size(); ++patchi)
    {
        if (psi_.mesh().boundaryMesh()[patchi].size())
        {
            label numBlocks = (psi_.mesh().boundaryMesh()[patchi].size() + NUM_THREADS_PER_BLOCK - 1) / NUM_THREADS_PER_BLOCK;
            cudaAddBoundaryDiagToInternalField<<<numBlocks, NUM_THREADS_PER_BLOCK>>>
            (
                psi_.mesh().boundaryMesh()[patchi].begin(),
                psi_.mesh().boundaryMesh()[patchi].end(),
                psi_.mesh().owner().cdata(),
                this->internalCoeffs_[patchi].component(cmpt).ref().data(),
                diag.data()
            );
            CHECK_LAST_CUDA_ERROR();
        }
    }
    deviceSynchronize();
}

template<template<class> class deviceField, class Type>
void Foam::deviceFvMatrix<deviceField, Type>::addCmptAvBoundaryDiag
(
    deviceField<scalar>& diag
) const
{
    const label nComps = pTraits<Type>::nComponents;
    for(label patchi=0; patchi<psi_.mesh().boundaryMesh().size(); ++patchi)
    {
        if (psi_.mesh().boundaryMesh()[patchi].size())
        {
            label numBlocks = (psi_.mesh().boundaryMesh()[patchi].size() + NUM_THREADS_PER_BLOCK - 1) / NUM_THREADS_PER_BLOCK;
            cudaAddCmptAvBoundaryDiagToInternalField<nComps><<<numBlocks, NUM_THREADS_PER_BLOCK>>>
            (
                psi_.mesh().boundaryMesh()[patchi].begin(),
                psi_.mesh().boundaryMesh()[patchi].end(),
                psi_.mesh().owner().cdata(),
                reinterpret_cast<const double*>(this->internalCoeffs_[patchi].cdata()),
                diag.data()
            );
            CHECK_LAST_CUDA_ERROR();
        }
    }
    deviceSynchronize();
}


template<template<class> class deviceField, class Type>
void Foam::deviceFvMatrix<deviceField, Type>::addBoundarySource
(
    deviceField<Type>& source,
    const bool couples
) const
{
    const label nComps = pTraits<Type>::nComponents;
    for(int patchi=0; patchi<psi_.mesh().boundaryMesh().size(); ++patchi)
    {
        if (psi_.mesh().boundaryMesh()[patchi].size())
        {
            int numBlocks = (psi_.mesh().boundaryMesh()[patchi].size() + NUM_THREADS_PER_BLOCK - 1) / NUM_THREADS_PER_BLOCK;
            if (!psi_.boundaryField()[patchi].coupled())
            {
                cudaAddToSource<nComps><<<numBlocks, NUM_THREADS_PER_BLOCK>>>
                (
                    psi_.mesh().boundaryMesh()[patchi].begin(),
                    psi_.mesh().boundaryMesh()[patchi].end(),
                    psi_.mesh().owner().cdata(),
                    reinterpret_cast<const double *>(this->boundaryCoeffs_[patchi].cdata()),
                    reinterpret_cast<double *>(source.data())
                );
                CHECK_LAST_CUDA_ERROR();
            }
            else if (couples)
            {
                cudaCoupledAddToSource<nComps><<<numBlocks, NUM_THREADS_PER_BLOCK>>>
                (
                    psi_.mesh().boundaryMesh()[patchi].begin(),
                    psi_.mesh().boundaryMesh()[patchi].end(),
                    psi_.mesh().owner().cdata(),
                    reinterpret_cast<const double *>(this->boundaryCoeffs_[patchi].cdata()),
                    reinterpret_cast<const double*>(psi_.boundaryField()[patchi].patchNeighbourField().cref().cdata()),
                    reinterpret_cast<double*>(source.data())
                );
                CHECK_LAST_CUDA_ERROR();
            }
        }
    }
    deviceSynchronize();
    return;
}
// * * * * * * * * * * * *  Explicit instantiations * * * * * * * * * * * *  //

template void Foam::deviceFvMatrix<Foam::cudaField, Foam::scalar>::setReference
(
    const label celli,
    const scalar& value,
    const bool forceReference
);

template void Foam::deviceFvMatrix<Foam::cudaField, Foam::scalar>::addBoundaryDiag
(
    cudaField<scalar>& diag,
    const direction cmpt
) const;

template void Foam::deviceFvMatrix<Foam::cudaField, Foam::vector>::addBoundaryDiag
(
    cudaField<scalar>& diag,
    const direction cmpt
) const;

template void Foam::deviceFvMatrix<Foam::cudaField, Foam::scalar>::addCmptAvBoundaryDiag
(
    cudaField<scalar>& diag
) const;

template void Foam::deviceFvMatrix<Foam::cudaField, Foam::vector>::addCmptAvBoundaryDiag
(
    cudaField<scalar>& diag
) const;

template void Foam::deviceFvMatrix<Foam::cudaField, Foam::scalar>::addBoundarySource
(
    cudaField<scalar>& source,
    const bool couples
) const;

template void Foam::deviceFvMatrix<Foam::cudaField, Foam::vector>::addBoundarySource
(
    cudaField<vector>& source,
    const bool couples
) const;
// ************************************************************************* //

} // End namespace Foam

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

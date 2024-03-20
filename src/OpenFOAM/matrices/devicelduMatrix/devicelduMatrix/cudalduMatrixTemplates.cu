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

#include "devicelduMatrix.H"
#include "deviceField.H"
#include "kernels.H"
#include "global.cuh"

// * * * * * * * * * * * * * * * * CUDA Kernels  * * * * * * * * * * * * * * //

template<int nComps>
__global__
void cudaComputeH
(
    const int nInternalFaces,
    const int* const uPtr,
    const int* const lPtr,
    const double* const lowerPtr,
    const double* const upperPtr,
    const double* const psiPtr,
          double* const HpsiPtr
)
{
    int facei = blockIdx.x * blockDim.x + threadIdx.x;
    if (facei < nInternalFaces)
    {
        for (int iCompt=0; iCompt<nComps; ++iCompt)
        {
            atomicAdd(&HpsiPtr[iCompt + nComps*uPtr[facei]], -lowerPtr[facei]*psiPtr[iCompt + nComps*lPtr[facei]]);
            atomicAdd(&HpsiPtr[iCompt + nComps*lPtr[facei]], -upperPtr[facei]*psiPtr[iCompt + nComps*uPtr[facei]]);
        }
    }
}

template<int nComps>
__global__
void cudaComputeFaceH
(
    const int nInternalFaces,
    const int* const uPtr,
    const int* const lPtr,
    const double* const lowerPtr,
    const double* const upperPtr,
    const double* const psiPtr,
          double* const faceHpsiPtr
)
{
    int facei = blockIdx.x * blockDim.x + threadIdx.x;
    if (facei < nInternalFaces)
    {
        for (int iCompt=0; iCompt<nComps; ++iCompt)
        {
           faceHpsiPtr[iCompt + nComps*facei] =
                upperPtr[facei]*psiPtr[iCompt + nComps*uPtr[facei]]
              - lowerPtr[facei]*psiPtr[iCompt + nComps*lPtr[facei]];
        }
    }
}

// * * * * * * * * * * * *  Public Member Functions * * * * * * * * * * * *  //

template<template<class> class deviceField>
template<class Type>
Foam::tmp<deviceField<Type>> Foam::devicelduMatrix<deviceField>::H(const deviceField<Type>& psi) const
{
    tmp<deviceField<Type>> tHpsi
    (
        new deviceField<Type>(this->mesh().nInternalFaces(), Zero)
    );

    if (this->lowerPtr_ || this->upperPtr_)
    {
        const label nComps = pTraits<Type>::nComponents;
        const int numBlocks = (this->mesh().nInternalFaces() + NUM_THREADS_PER_BLOCK - 1) / NUM_THREADS_PER_BLOCK;
        cudaComputeH<nComps><<<numBlocks, NUM_THREADS_PER_BLOCK>>>
        (
            this->mesh().nInternalFaces(),
            this->mesh().neighbour().cdata(),
            this->mesh().owner().cdata(),
            this->lower().cdata(),
            this->upper().cdata(),
            reinterpret_cast<const double*>(psi.cdata()),
            reinterpret_cast<double*>(tHpsi.ref().data())
        );
        deviceSynchronize();
    }

    return tHpsi;
}

template<template<class> class deviceField>
template<class Type>
Foam::tmp<deviceField<Type>>
Foam::devicelduMatrix<deviceField>::faceH(const deviceField<Type>& psi) const
{
    if (this->lowerPtr_ || this->upperPtr_)
    {
        tmp<deviceField<Type>> tfaceHpsi
        (
            new deviceField<Type>(this->mesh().nInternalFaces(), Zero)
        );

        const label nComps = pTraits<Type>::nComponents;
        const int numBlocks = (this->mesh().nInternalFaces() + NUM_THREADS_PER_BLOCK - 1) / NUM_THREADS_PER_BLOCK;
        cudaComputeFaceH<nComps><<<numBlocks, NUM_THREADS_PER_BLOCK>>>
        (
            this->mesh().nInternalFaces(),
            this->mesh().neighbour().cdata(),
            this->mesh().owner().cdata(),
            this->lower().cdata(),
            this->upper().cdata(),
            reinterpret_cast<const double*>(psi.cdata()),
            reinterpret_cast<double*>(tfaceHpsi.ref().data())
        );
        deviceSynchronize();

        return tfaceHpsi;
    }

    FatalErrorInFunction
        << "Cannot calculate faceH"
           " the matrix does not have any off-diagonal coefficients."
        << exit(FatalError);

    return nullptr;
}

template<template<class> class deviceField>
template<class Type>
Foam::tmp<deviceField<Type>>
Foam::devicelduMatrix<deviceField>::faceH(const tmp<deviceField<Type>>& tpsi) const
{
    tmp<deviceField<Type>> tfaceHpsi(faceH(tpsi()));
    tpsi.clear();
    return tfaceHpsi;
}

// * * * * * * * * * * * *  Explicit instantiations * * * * * * * * * * * *  //

template Foam::tmp<Foam::cudaField<Foam::scalar>>
Foam::devicelduMatrix<Foam::cudaField>::H
(
    const cudaField<scalar>& psi
) const;

template Foam::tmp<Foam::cudaField<Foam::vector>>
Foam::devicelduMatrix<Foam::cudaField>::H
(
    const cudaField<vector>& psi
) const;

template Foam::tmp<Foam::cudaField<Foam::scalar>>
Foam::devicelduMatrix<Foam::cudaField>::faceH
(
    const cudaField<scalar>& psi
) const;

template Foam::tmp<Foam::cudaField<Foam::vector>>
Foam::devicelduMatrix<Foam::cudaField>::faceH
(
    const cudaField<vector>& psi
) const;

template Foam::tmp<Foam::cudaField<Foam::scalar>>
Foam::devicelduMatrix<Foam::cudaField>::faceH
(
    const tmp<cudaField<scalar>>& tpsi
) const;

template Foam::tmp<Foam::cudaField<Foam::vector>>
Foam::devicelduMatrix<Foam::cudaField>::faceH
(
    const tmp<cudaField<vector>>& tpsi
) const;

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //


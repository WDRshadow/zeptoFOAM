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
#include "cudaField.H"
#include "kernels.H"
#include "global.cuh"

// * * * * * * * * * * * * * * * * CUDA Kernels  * * * * * * * * * * * * * * //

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
        HpsiPtr[uPtr[facei]] -= lowerPtr[facei]*psiPtr[lPtr[facei]];
        HpsiPtr[lPtr[facei]] -= upperPtr[facei]*psiPtr[uPtr[facei]];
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
        int numBlocks = this->mesh().nCells() / NUM_THREADS_PER_BLOCK + 1;     
        cudaComputeH<nComps><<<numBlocks, NUM_THREADS_PER_BLOCK>>>     
        (
            this->mesh().nInternalFaces(),
            this->mesh().neighbour().cdata(),
            this->mesh().owner().cdata(),
            this->lower().cdata(),
            this->upper().cdata(),
            psi.cdata(),
            reinterpret_cast<double*>(tHpsi.ref().data())
        );
        deviceSynchronize();
    }
    
    return tHpsi;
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


// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //


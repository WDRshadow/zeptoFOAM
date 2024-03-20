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

__global__
void cudaComputeSumADiag
(
    const int nCells,
    const double * const diag,
    double * const sumA
)
{
    int celli = blockIdx.x * blockDim.x + threadIdx.x;
    if (celli < nCells)
    {
        sumA[celli] = diag[celli];
    }
}

__global__
void cudaComputeSumAOffDiag
(
    const int nInternalFaces,
    const int * const owner,
    const int * const neighbour,
    const double * const upper,
    const double * const lower,
    double * const sumA
)
{
    int facei = blockIdx.x * blockDim.x + threadIdx.x;
    if (facei < nInternalFaces)
    {
        int own = owner[facei];
        int nei = neighbour[facei];
        atomicAdd(&sumA[own], upper[facei]);
        atomicAdd(&sumA[nei], lower[facei]);
    }
}

__global__
void cudaComputeSumAInterfaces
(
    const int beginFace,
    const int endFace,
    const int * const owner,
    const double * const intBouCoeffs,
    double * const sumA
)
{
    int iLocFace = blockIdx.x * blockDim.x + threadIdx.x;
    int facei = beginFace + iLocFace;
    if (facei < endFace)
    {
        // Extract indices
        int own = owner[facei];
        atomicAdd(&sumA[own],-intBouCoeffs[iLocFace]);
    }
}

__global__
void cudaComputeAmulDiag
(
    const int nCells,
    const double * const diag,
    const double * const psi,
    double * const Apsi
)
{
    int celli = blockIdx.x * blockDim.x + threadIdx.x;
    if (celli < nCells)
    {
        Apsi[celli] = diag[celli]*psi[celli];
    }
}

__global__
void cudaComputeAmulOffDiag
(
    const int nInternalFaces,
    const int * const owner,
    const int * const neighbour,
    const double * const upper,
    const double * const lower,
    const double * const psi,
    double * const Apsi
)
{
    int facei = blockIdx.x * blockDim.x + threadIdx.x;
    if (facei < nInternalFaces)
    {
        int own = owner[facei];
        int nei = neighbour[facei];
        atomicAdd(&Apsi[own], upper[facei]*psi[nei]);
        atomicAdd(&Apsi[nei], lower[facei]*psi[own]);
    }
}

__global__
void cudaComputeNormFactor
(
    const int size,
    const double * const Apsi,
    const double * const avgPsiSumA,
    const double * const source,
    double * const normFactor
)
{
    __shared__ double temp[NUM_THREADS_PER_BLOCK];
    int celli    = blockIdx.x * blockDim.x + threadIdx.x;
    int celliLoc = threadIdx.x;
    temp[celliLoc] = 0.0;
    if (celli < size)
    {
        temp[celliLoc] =  std::abs(Apsi[celli]   - avgPsiSumA[celli]) +
                          std::abs(source[celli] - avgPsiSumA[celli]);

        __syncthreads();

        if (celliLoc == 0)
        {
            double sum = 0;
            for (int iThread = 0; iThread < NUM_THREADS_PER_BLOCK; ++iThread)
            {
                sum += temp[iThread];
            }
            atomicAdd(normFactor, sum);
        }
    }
}

// * * * * * * * * * * * *  Public Member Functions * * * * * * * * * * * *  //

//- Sum the coefficients on each row of the matrix
template<template<class> class deviceField>
void Foam::devicelduMatrix<deviceField>::sumA
(
    deviceField<scalar>& sumA
) const
{
    int numBlocks = (this->mesh_.nCells() + NUM_THREADS_PER_BLOCK - 1) / NUM_THREADS_PER_BLOCK;
    cudaComputeSumADiag<<<numBlocks, NUM_THREADS_PER_BLOCK>>>
    (
        this->mesh_.nCells(),
        this->diagPtr_->cdata(),
        sumA.data()
    );
    CHECK_LAST_CUDA_ERROR();
    deviceSynchronize();
    numBlocks = (this->mesh_.nInternalFaces() + NUM_THREADS_PER_BLOCK - 1) / NUM_THREADS_PER_BLOCK;
    cudaComputeSumAOffDiag<<<numBlocks, NUM_THREADS_PER_BLOCK>>>
    (
        this->mesh_.nInternalFaces(),
        this->mesh_.owner().cdata(),
        this->mesh_.neighbour().cdata(),
        this->upperPtr_->cdata(),
        (this->symmetric()) ? this->upperPtr_->cdata() : this->lowerPtr_->cdata(),
        sumA.data()
    );
    CHECK_LAST_CUDA_ERROR();
    deviceSynchronize();
    return;
}

//- Sum the coefficients on each row of the matrix
template<template<class> class deviceField>
void Foam::devicelduMatrix<deviceField>::sumA
(
    deviceField<scalar>& sumA,
    const FieldField<deviceField, scalar>& interfaceBouCoeffs,
    const UPtrList<const devicelduInterfaceField<deviceField>>& interfaces

) const
{
    int numBlocks = this->mesh_.nCells() / NUM_THREADS_PER_BLOCK + 1;
    cudaComputeSumADiag<<<numBlocks, NUM_THREADS_PER_BLOCK>>>
    (
        this->mesh_.nCells(),
        this->diagPtr_->cdata(),
        sumA.data()
    );
    CHECK_LAST_CUDA_ERROR();
    deviceSynchronize();
    numBlocks = this->mesh_.nInternalFaces() / NUM_THREADS_PER_BLOCK + 1;
    cudaComputeSumAOffDiag<<<numBlocks, NUM_THREADS_PER_BLOCK>>>
    (
        this->mesh_.nInternalFaces(),
        this->mesh_.owner().cdata(),
        this->mesh_.neighbour().cdata(),
        this->upperPtr_->cdata(),
        (this->symmetric()) ? this->upperPtr_->cdata() : this->lowerPtr_->cdata(),
        sumA.data()
    );
    CHECK_LAST_CUDA_ERROR();
    deviceSynchronize();

    // Add the interface internal coefficients to diagonal
    // and the interface boundary coefficients to the sum-off-diagonal
    forAll(interfaces, patchi)
    {
        if (interfaces.set(patchi))
        {
            numBlocks = (this->mesh_.boundaryMesh()[patchi].size() + 1) / NUM_THREADS_PER_BLOCK + 1;
            cudaComputeSumAInterfaces<<<numBlocks, NUM_THREADS_PER_BLOCK>>>
            (
                this->mesh_.boundaryMesh()[patchi].begin(),
                this->mesh_.boundaryMesh()[patchi].end(),
                this->mesh_.owner().cdata(),
                interfaceBouCoeffs[patchi].cdata(),
                sumA.data()
            );
            CHECK_LAST_CUDA_ERROR();
            deviceSynchronize();
        }
    }
    return;
}



//- Matrix multiplication with updated interfaces.
template<template<class> class deviceField>
void Foam::devicelduMatrix<deviceField>::Amul
(
    deviceField<scalar>& Apsi,
    const deviceField<scalar>& psi
    /* const FieldField<Field, scalar>&,
    const lduInterfaceFieldPtrsList&,
    const direction cmpt */
) const
{
    int numBlocks = (mesh_.nCells() + NUM_THREADS_PER_BLOCK - 1) / NUM_THREADS_PER_BLOCK;
    cudaComputeAmulDiag<<<numBlocks, NUM_THREADS_PER_BLOCK>>>
    (
        mesh_.nCells(),
        this->diagPtr_->cdata(),
        psi.cdata(),
        Apsi.data()
    );
    CHECK_LAST_CUDA_ERROR();
    cudaDeviceSynchronize();
    numBlocks = (this->mesh_.nInternalFaces() + NUM_THREADS_PER_BLOCK - 1) / NUM_THREADS_PER_BLOCK;
    cudaComputeAmulOffDiag<<<numBlocks, NUM_THREADS_PER_BLOCK>>>
    (
        this->mesh_.nInternalFaces(),
        this->mesh_.owner().cdata(),
        this->mesh_.neighbour().cdata(),
        this->upperPtr_->cdata(),
        (this->symmetric()) ? this->upperPtr_->cdata() : this->lowerPtr_->cdata(),
        psi.cdata(),
        Apsi.data()
    );
    CHECK_LAST_CUDA_ERROR();
    deviceSynchronize();
    return;
}

//- Matrix multiplication with updated interfaces.
template<template<class> class deviceField>
void Foam::devicelduMatrix<deviceField>::Amul
(
    deviceField<scalar>& Apsi,
    const deviceField<scalar>& psi,
    const FieldField<deviceField, scalar>& interfaceBouCoeffs,
    const UPtrList<const devicelduInterfaceField<deviceField>>& interfaces,
    const direction cmpt
) const
{
    const label startRequest = UPstream::nRequests();

    // Initialise the update of interfaced interfaces
    initMatrixInterfaces
    (
        true,
        interfaceBouCoeffs,
        interfaces,
        psi,
        Apsi,
        cmpt
    );

    int numBlocks = mesh_.nCells() / NUM_THREADS_PER_BLOCK + 1;
    cudaComputeAmulDiag<<<numBlocks, NUM_THREADS_PER_BLOCK>>>
    (
        mesh_.nCells(),
        this->diagPtr_->cdata(),
        psi.cdata(),
        Apsi.data()
    );
    CHECK_LAST_CUDA_ERROR();
    cudaDeviceSynchronize();
    numBlocks = this->mesh_.nInternalFaces() / NUM_THREADS_PER_BLOCK + 1;
    cudaComputeAmulOffDiag<<<numBlocks, NUM_THREADS_PER_BLOCK>>>
    (
        this->mesh_.nInternalFaces(),
        this->mesh_.owner().cdata(),
        this->mesh_.neighbour().cdata(),
        this->upperPtr_->cdata(),
        (this->symmetric()) ? this->upperPtr_->cdata() : this->lowerPtr_->cdata(),
        psi.cdata(),
        Apsi.data()
    );
    CHECK_LAST_CUDA_ERROR();
    deviceSynchronize();

    // Update interface interfaces
    updateMatrixInterfaces
    (
        true,
        interfaceBouCoeffs,
        interfaces,
        psi,
        Apsi,
        cmpt,
        startRequest
    );
    return;
}
//- Matrix transpose multiplication with updated interfaces.
template<template<class> class deviceField>
void Foam::devicelduMatrix<deviceField>::Tmul
(
    deviceField<scalar>& Apsi,
    const deviceField<scalar>& psi
    /* const FieldField<Field, scalar>&,
    const lduInterfaceFieldPtrsList&,
    const direction cmpt */
) const
{
    int numBlocks = (mesh_.nCells() + NUM_THREADS_PER_BLOCK - 1) / NUM_THREADS_PER_BLOCK;
    cudaComputeAmulDiag<<<numBlocks, NUM_THREADS_PER_BLOCK>>>
    (
        mesh_.nCells(),
        this->diagPtr_->cdata(),
        psi.cdata(),
        Apsi.data()
    );
    CHECK_LAST_CUDA_ERROR();
    cudaDeviceSynchronize();
    numBlocks = (this->mesh_.nInternalFaces() + NUM_THREADS_PER_BLOCK - 1) / NUM_THREADS_PER_BLOCK;
    cudaComputeAmulOffDiag<<<numBlocks, NUM_THREADS_PER_BLOCK>>>
    (
        this->mesh_.nInternalFaces(),
        this->mesh_.owner().cdata(),
        this->mesh_.neighbour().cdata(),
        (this->symmetric()) ? this->upperPtr_->cdata() : this->lowerPtr_->cdata(),
        this->upperPtr_->cdata(),
        psi.cdata(),
        Apsi.data()
    );
    CHECK_LAST_CUDA_ERROR();
    deviceSynchronize();
    return;
}

//- Matrix transpose multiplication with updated interfaces.
template<template<class> class deviceField>
void Foam::devicelduMatrix<deviceField>::Tmul
(
    deviceField<scalar>& Apsi,
    const deviceField<scalar>& psi,
    const FieldField<deviceField, scalar>& interfaceIntCoeffs,
    const UPtrList<const devicelduInterfaceField<deviceField>>& interfaces,
    const direction cmpt
) const
{
    const label startRequest = UPstream::nRequests();

    // Initialise the update of interfaced interfaces
    initMatrixInterfaces
    (
        true,
        interfaceIntCoeffs,
        interfaces,
        psi,
        Apsi,
        cmpt
    );

    int numBlocks = (mesh_.nCells() + NUM_THREADS_PER_BLOCK - 1) / NUM_THREADS_PER_BLOCK;
    cudaComputeAmulDiag<<<numBlocks, NUM_THREADS_PER_BLOCK>>>
    (
        mesh_.nCells(),
        this->diagPtr_->cdata(),
        psi.cdata(),
        Apsi.data()
    );
    CHECK_LAST_CUDA_ERROR();
    cudaDeviceSynchronize();
    numBlocks = (this->mesh_.nInternalFaces() + NUM_THREADS_PER_BLOCK - 1) / NUM_THREADS_PER_BLOCK;
    cudaComputeAmulOffDiag<<<numBlocks, NUM_THREADS_PER_BLOCK>>>
    (
        this->mesh_.nInternalFaces(),
        this->mesh_.owner().cdata(),
        this->mesh_.neighbour().cdata(),
        (this->symmetric()) ? this->upperPtr_->cdata() : this->lowerPtr_->cdata(),
        this->upperPtr_->cdata(),
        psi.cdata(),
        Apsi.data()
    );
    CHECK_LAST_CUDA_ERROR();
    deviceSynchronize();
    // Update interface interfaces
    updateMatrixInterfaces
    (
        true,
        interfaceIntCoeffs,
        interfaces,
        psi,
        Apsi,
        cmpt,
        startRequest
    );
    return;
}
//- Return the matrix norm used to normalise the residual for the
//- stopping criterion
template<template<class> class deviceField>
Foam::scalar Foam::devicelduMatrix<deviceField>::solver::normFactor
(
    const deviceField<scalar>& psi,
    const deviceField<scalar>& source,
    const deviceField<scalar>& Apsi,
    deviceField<scalar>& tmpField
) const
{
    // --- Calculate A dot reference value of psi
    //matrix_.sumA(tmpField);
    matrix_.sumA(tmpField, this->interfaceBouCoeffs_, this->interfaces_);

    label psiSize = psi.size();
    scalar psiSum = psi.sum();
    sumReduce(psiSum, psiSize, UPstream::msgType(), this->matrix().mesh().openFoamMesh().comm());

    tmpField *= psiSum/psiSize;

    scalar result = 0;
    deviceField<scalar> temp(1);
    temp.copyIn(&result);
    int numBlocks = (psi.size() + NUM_THREADS_PER_BLOCK - 1) / NUM_THREADS_PER_BLOCK;
    cudaComputeNormFactor<<<numBlocks, NUM_THREADS_PER_BLOCK>>> // |Apsi - tmpField| - |source - tmpField|
    (
        psi.size(),
        Apsi.cdata(),
        tmpField.cdata(),
        source.cdata(),
        temp.data()
    );
    CHECK_LAST_CUDA_ERROR();
    deviceSynchronize();
    temp.copyOut(&result);
    reduce(result, sumOp<scalar>(), UPstream::msgType(), this->matrix().mesh().openFoamMesh().comm());
    return result + solverPerformance::small_;

    // Equivalent at convergence:
    // return 2*gSumMag(source) + solverPerformance::small_;

}

// * * * * * * * * * * * *  Explicit instantiations * * * * * * * * * * * *  //

template void Foam::devicelduMatrix<Foam::cudaField>::sumA
(
    Foam::cudaField<Foam::scalar>& sumA
) const;

template void Foam::devicelduMatrix<Foam::cudaField>::sumA
(
    cudaField<scalar>& sumA,
    const FieldField<cudaField, scalar>& interfaceBouCoeffs,
    const UPtrList<const devicelduInterfaceField<cudaField>>& interfaces
) const;

    template void Foam::devicelduMatrix<Foam::cudaField>::Amul
(
    cudaField<scalar>& Apsi,
    const cudaField<scalar>& psi
    /* const FieldField<Field, scalar>&,
    const lduInterfaceFieldPtrsList&,
    const direction cmpt */
) const;

template void Foam::devicelduMatrix<Foam::cudaField>::Amul
(
    cudaField<scalar>& Apsi,
    const cudaField<scalar>& psi,
    const FieldField<cudaField, scalar>& interfaceBouCoeffs,
    const UPtrList<const devicelduInterfaceField<cudaField>>& interfaces,
    const direction cmpt
) const;

template void Foam::devicelduMatrix<Foam::cudaField>::Tmul
(
    cudaField<scalar>& Apsi,
    const cudaField<scalar>& psi,
    const FieldField<cudaField, scalar>& interfaceIntCoeffs,
    const UPtrList<const devicelduInterfaceField<cudaField>>& interfaces,
    const direction cmpt
) const;

template void Foam::devicelduMatrix<Foam::cudaField>::Tmul
(
    cudaField<scalar>& Apsi,
    const cudaField<scalar>& psi
    /* const FieldField<Field, scalar>&,
    const lduInterfaceFieldPtrsList&,
    const direction cmpt */
) const;

template Foam::scalar Foam::devicelduMatrix<Foam::cudaField>::solver::normFactor
(
    const cudaField<scalar>& psi,
    const cudaField<scalar>& source,
    const cudaField<scalar>& Apsi,
    cudaField<scalar>& tmpField
) const;

// ************************************************************************* //

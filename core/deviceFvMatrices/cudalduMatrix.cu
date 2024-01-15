#include "devicelduMatrix.H"
#include "cudaField.H"
#include "cudalduMatrix.cuh"
#include "kernels.H"
#include "global.cuh"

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

//- Sum the coefficients on each row of the matrix
template<template<class> class deviceField>
void Foam::devicelduMatrix<deviceField>::sumA
(
    deviceField<scalar>& sumA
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
    return;
}

template void Foam::devicelduMatrix<Foam::cudaField>::sumA(Foam::cudaField<Foam::scalar>& sumA) const;

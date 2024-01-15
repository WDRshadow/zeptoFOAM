#include "devicelduMatrix.H"
#include "cpuField.H"
#include "cpulduMatrix.H"
#include "kernels.H"

//- Sum the coefficients on each row of the matrix
template<template<class> class deviceField>
void Foam::devicelduMatrix<deviceField>::sumA
(
    deviceField<scalar>& sumA
) const
{
    kernels::computeSumA
    (
        this->mesh_.nCells(),
        this->mesh_.nInternalFaces(),
        this->mesh_.owner().cdata(),
        this->mesh_.neighbour().cdata(),
        this->diagPtr_->cdata(),
        this->upperPtr_->cdata(),
        (this->symmetric()) ? this->upperPtr_->cdata() : this->lowerPtr_->cdata(),
        sumA.data()
    );
    deviceSynchronize();
    return;
}

template void Foam::devicelduMatrix<Foam::cpuField>::sumA(Foam::cpuField<Foam::scalar>& sumA) const;

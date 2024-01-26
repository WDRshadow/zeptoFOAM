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
#include "cpuField.H"
#include "kernels.H"

// * * * * * * * * * * * *  Public Member Functions * * * * * * * * * * * *  //

//- Sum the coefficients on each row of the matrix
template<template<class> class deviceField>
void Foam::devicelduMatrix<deviceField>::sumA
(
    deviceField<scalar>& sumA
) const
{
    const int* owner = this->mesh_.owner().cdata();
    const int* neighbour = this->mesh_.neighbour().cdata();
    const double* diag = this->diagPtr_->cdata();
    const double* upper = this->upperPtr_->cdata();
    const double* lower = (this->symmetric()) ? this->upperPtr_->cdata() : this->lowerPtr_->cdata();
    double* sumAPtr = sumA.data();
    for (int celli = 0; celli < this->mesh_.nCells(); ++celli)
    {
        sumAPtr[celli] = diag[celli];
    }

    for (int facei = 0; facei < this->mesh_.nInternalFaces(); ++facei)
    {
        int own = owner[facei];
        int nei = neighbour[facei];
        sumAPtr[own] += upper[facei];
        sumAPtr[nei] += lower[facei];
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
    const int*  owner = this->mesh_.owner().cdata();
    const int*  neighbour = this->mesh_.neighbour().cdata();
    const double*  diag = this->diagPtr_->cdata();
    const double*  upper = this->upperPtr_->cdata();
    const double*  lower = (this->symmetric()) ? this->upperPtr_->cdata() : this->lowerPtr_->cdata();
    const double*  psiPtr = psi.cdata();
    double* ApsiPtr = Apsi.data();
    for (int celli = 0; celli < this->mesh_.nCells(); ++celli)
    {
        ApsiPtr[celli] = diag[celli]*psiPtr[celli];
    }

    for (int facei = 0; facei < this->mesh_.nInternalFaces(); ++facei)
    {
        int own = owner[facei];
        int nei = neighbour[facei];
        ApsiPtr[own] += upper[facei]*psiPtr[nei];
        ApsiPtr[nei] += lower[facei]*psiPtr[own];
    }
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
    const int*  owner = this->mesh_.owner().cdata();
    const int*  neighbour = this->mesh_.neighbour().cdata();
    const double*  diag = this->diagPtr_->cdata();
    const double*  upper = this->upperPtr_->cdata();
    const double*  lower = (this->symmetric()) ? this->upperPtr_->cdata() : this->lowerPtr_->cdata();
    const double*  psiPtr = psi.cdata();
    double* ApsiPtr = Apsi.data();
    for (int celli = 0; celli < this->mesh_.nCells(); ++celli)
    {
        ApsiPtr[celli] = diag[celli]*psiPtr[celli];
    }

    for (int facei = 0; facei < this->mesh_.nInternalFaces(); ++facei)
    {
        int own = owner[facei];
        int nei = neighbour[facei];
        ApsiPtr[own] += lower[facei]*psiPtr[nei];
        ApsiPtr[nei] += upper[facei]*psiPtr[own];
    }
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
    matrix_.sumA(tmpField);

    tmpField *= psi.average();

    scalar result = 0;
    deviceField<scalar> temp(1);
    temp.copyIn(&result);
    const double* ApsiPtr = Apsi.cdata();
    const double* avgPsiSumA = tmpField.cdata();
    const double* sourcePtr = source.cdata();
    double* normFactor = temp.data();
    for (int celli = 0; celli < psi.size(); ++celli)
    {
        *normFactor += std::abs(ApsiPtr[celli]   - avgPsiSumA[celli]);
        *normFactor += std::abs(sourcePtr[celli] - avgPsiSumA[celli]);
    }
    temp.copyOut(&result);
    return result + solverPerformance::small_;

    // Equivalent at convergence:
    // return 2*gSumMag(source) + solverPerformance::small_;

}

// * * * * * * * * * * * *  Explicit instantiations * * * * * * * * * * * *  //

template void Foam::devicelduMatrix<Foam::cpuField>::sumA
(
    Foam::cpuField<Foam::scalar>& sumA
) const;

template void Foam::devicelduMatrix<Foam::cpuField>::Amul
(
    cpuField<scalar>& Apsi,
    const cpuField<scalar>& psi
    /* const FieldField<Field, scalar>&,
    const lduInterfaceFieldPtrsList&,
    const direction cmpt */
) const;

template void Foam::devicelduMatrix<Foam::cpuField>::Tmul
(
    cpuField<scalar>& Apsi,
    const cpuField<scalar>& psi
    /* const FieldField<Field, scalar>&,
    const lduInterfaceFieldPtrsList&,
    const direction cmpt */
) const;

template Foam::scalar Foam::devicelduMatrix<Foam::cpuField>::solver::normFactor
(
    const cpuField<scalar>& psi,
    const cpuField<scalar>& source,
    const cpuField<scalar>& Apsi,
    cpuField<scalar>& tmpField
) const;

// ************************************************************************* //
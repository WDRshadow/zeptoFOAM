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
//- Sum the coefficients on each row of the matrix
template<template<class> class deviceField>
void Foam::devicelduMatrix<deviceField>::sumA
(
    deviceField<scalar>& sumA,
    const FieldField<deviceField, scalar>& interfaceBouCoeffs,
    const UPtrList<const devicelduInterfaceField<deviceField>>& interfaces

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

    // Add the interface internal coefficients to diagonal
    // and the interface boundary coefficients to the sum-off-diagonal
    forAll(interfaces, patchi)
    {
        if (interfaces.set(patchi))
        {
            const int beginFace = this->mesh_.boundaryMesh()[patchi].begin();
            const int endFace = this->mesh_.boundaryMesh()[patchi].end();
            const deviceField<scalar>& pCoeffs = interfaceBouCoeffs[patchi];
            for(int facei=beginFace; facei<endFace; ++facei)
            {
                // Extract indices
                int iLocFace = facei - beginFace;
                sumAPtr[owner[facei]] -= pCoeffs[iLocFace];
            }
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
) const
{
    const label startRequest = UPstream::nRequests();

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
    const int*  owner = this->mesh_.owner().cdata();
    const int*  neighbour = this->mesh_.neighbour().cdata();
    const double*  diag = this->diagPtr_->cdata();
    const double*  upper = this->upperPtr_->cdata();
    const double*  lower = (this->symmetric()) ? this->upperPtr_->cdata() : this->lowerPtr_->cdata();
    const double*  psiPtr = psi.cdata();
    double* ApsiPtr = Apsi.data();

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
    matrix_.sumA(tmpField, this->interfaceBouCoeffs_, this->interfaces_);
    //matrix_.sumA(tmpField);
    label psiSize = psi.size();
    scalar psiSum = psi.sum();
    sumReduce(psiSum, psiSize, UPstream::msgType(), this->matrix().mesh().openFoamMesh().comm());

    tmpField *= psiSum/psiSize;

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
    reduce(result, sumOp<scalar>(), UPstream::msgType(), this->matrix().mesh().openFoamMesh().comm());
    return result + solverPerformance::small_;

    // Equivalent at convergence:
    // return 2*gSumMag(source) + solverPerformance::small_;

}

// * * * * * * * * * * * *  Explicit instantiations * * * * * * * * * * * *  //

template void Foam::devicelduMatrix<Foam::cpuField>::sumA
(
    Foam::cpuField<Foam::scalar>& sumA
) const;

template void Foam::devicelduMatrix<Foam::cpuField>::sumA
(
    Foam::cpuField<Foam::scalar>& sumA,
    const FieldField<cpuField, scalar>& interfaceBouCoeffs,
    const UPtrList<const devicelduInterfaceField<cpuField>>& interfaces
) const;

template void Foam::devicelduMatrix<Foam::cpuField>::Amul
(
    cpuField<scalar>& Apsi,
    const cpuField<scalar>& psi,
    const FieldField<cpuField, scalar>& interfaceBouCoeffs,
    const UPtrList<const devicelduInterfaceField<cpuField>>& interfaces,
    const direction cmpt
) const;

template void Foam::devicelduMatrix<Foam::cpuField>::Amul
(
    cpuField<scalar>& Apsi,
    const cpuField<scalar>& psi
) const;

template void Foam::devicelduMatrix<Foam::cpuField>::Tmul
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
    const cpuField<scalar>& psi,
    const FieldField<cpuField, scalar>& interfaceIntCoeffs,
    const UPtrList<const devicelduInterfaceField<cpuField>>& interfaces,
    const direction cmpt
) const;

template Foam::scalar Foam::devicelduMatrix<Foam::cpuField>::solver::normFactor
(
    const cpuField<scalar>& psi,
    const cpuField<scalar>& source,
    const cpuField<scalar>& Apsi,
    cpuField<scalar>& tmpField
) const;

// ************************************************************************* //

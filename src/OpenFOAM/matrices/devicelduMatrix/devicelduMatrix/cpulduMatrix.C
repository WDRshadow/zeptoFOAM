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
void Foam::devicelduMatrix::sumA
(
    deviceField<scalar>& sumA

) const
{
    const label nCells = this->mesh_.nCells();
    const label nFaces = this->mesh_.nInternalFaces();

    const deviceField<label>& owner = this->mesh_.owner();
    const deviceField<label>& neighbour = this->mesh_.neighbour();
    const deviceField<scalar>& diag = *(this->diagPtr_);
    const deviceField<scalar>& upper = *(this->upperPtr_);
    const deviceField<scalar>& lower = (this->symmetric()) ? *(this->upperPtr_) : *(this->lowerPtr_);
    /* deviceField<scalar>& sumA = sumA; */
    for (int celli = 0; celli < nCells; ++celli)
    {
        sumA[celli] = diag[celli];
    }

    for (int facei = 0; facei < nFaces; ++facei)
    {
        sumA[owner[facei]] += upper[facei];
        sumA[neighbour[facei]] += lower[facei];
    }

    return;
}
//- Sum the coefficients on each row of the matrix
void Foam::devicelduMatrix::sumA
(
    deviceField<scalar>& sumA,
    const FieldField<deviceField, scalar>& interfaceBouCoeffs,
    const UPtrList<const devicelduInterfaceField>& interfaces

) const
{

    //- Sum the coefficients on each row of the matrix
    this->sumA(sumA);

    // Add the interface internal coefficients to diagonal
    // and the interface boundary coefficients to the sum-off-diagonal
    forAll(interfaces, patchi)
    {
        if (interfaces.set(patchi))
        {
            const int beginFace = this->mesh_.boundaryMesh()[patchi].begin();
            const int patchSize = this->mesh_.boundaryMesh()[patchi].size();

            const deviceField<label>& owner = this->mesh_.owner();
            const deviceField<scalar>& pCoeffs = interfaceBouCoeffs[patchi];
            /* deviceField<scalar>& sumA = sumA; */
            for(int facei = 0; facei < patchSize; ++facei)
            {
                sumA[owner[facei + beginFace]] -= pCoeffs[facei];
            }
        }
    }

    return;
}

void Foam::devicelduMatrix::Amul
(
    deviceField<scalar>& Apsi,
    const deviceField<scalar>& psi
) const
{
    const label nCells = this->mesh_.nCells();
    const label nFaces = this->mesh_.nInternalFaces();

    const deviceField<label>& owner = this->mesh_.owner();
    const deviceField<label>& neighbour = this->mesh_.neighbour();
    const deviceField<scalar>& diag = *(this->diagPtr_);
    const deviceField<scalar>& upper = *(this->upperPtr_);
    const deviceField<scalar>& lower = (this->symmetric()) ? *(this->upperPtr_) : *(this->lowerPtr_);
    /* const deviceField<scalar>& psi = psi; */
    /* deviceField<scalar>& Apsi = Apsi; */
    for (int celli = 0; celli < nCells; ++celli)
    {
        Apsi[celli] = diag[celli]*psi[celli];
    }

    for (int facei = 0; facei < nFaces; ++facei)
    {
        Apsi[owner[facei]] += upper[facei]*psi[neighbour[facei]];
        Apsi[neighbour[facei]] += lower[facei]*psi[owner[facei]];
    }

    return;
}

void Foam::devicelduMatrix::Amul
(
    deviceField<scalar>& Apsi,
    const deviceField<scalar>& psi,
    const FieldField<deviceField, scalar>& interfaceBouCoeffs,
    const UPtrList<const devicelduInterfaceField>& interfaces,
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

    this->Amul(Apsi, psi);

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

void Foam::devicelduMatrix::Tmul
(
    deviceField<scalar>& Apsi,
    const deviceField<scalar>& psi
) const
{
    const label nCells = this->mesh_.nCells();
    const label nFaces = this->mesh_.nInternalFaces();

    const deviceField<label>& owner = this->mesh_.owner();
    const deviceField<label>& neighbour = this->mesh_.neighbour();
    const deviceField<scalar>& diag = *(this->diagPtr_);
    const deviceField<scalar>& upper = *(this->upperPtr_);
    const deviceField<scalar>& lower = (this->symmetric()) ? *(this->upperPtr_) : *(this->lowerPtr_);
    /* const deviceField<scalar>& psi = psi; */
    /* deviceField<scalar>& sumA = sumA; */
    for (int celli = 0; celli < nCells; ++celli)
    {
        Apsi[celli] = diag[celli]*psi[celli];
    }

    for (int facei = 0; facei < nFaces; ++facei)
    {
        Apsi[owner[facei]] += lower[facei]*psi[neighbour[facei]];
        Apsi[neighbour[facei]] += upper[facei]*psi[owner[facei]];
    }
    return;
}

void Foam::devicelduMatrix::Tmul
(
    deviceField<scalar>& Apsi,
    const deviceField<scalar>& psi,
    const FieldField<deviceField, scalar>& interfaceIntCoeffs,
    const UPtrList<const devicelduInterfaceField>& interfaces,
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

    this->Tmul(Apsi, psi);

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

Foam::scalar Foam::devicelduMatrix::solver::normFactor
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
    scalar psiSum = sum(psi);
    sumReduce(psiSum, psiSize, UPstream::msgType(), this->matrix().mesh().openFoamMesh().comm());

    tmpField *= psiSum/psiSize;

    scalar result = 0;
    deviceField<scalar> temp(1);
    temp.copyIn(&result);

    const label size = psi.size();
    for (int celli = 0; celli < size; ++celli)
    {
        temp[0] += std::abs(Apsi[celli]   - tmpField[celli]);
        temp[0] += std::abs(source[celli] - tmpField[celli]);
    }
    temp.copyOut(&result);
    reduce(result, sumOp<scalar>(), UPstream::msgType(), this->matrix().mesh().openFoamMesh().comm());
    return result + solverPerformance::small_;

    // Equivalent at convergence:
    // return 2*gSumMag(source) + solverPerformance::small_;

}

// ************************************************************************* //

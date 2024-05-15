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

#include "cpulduMatrixExecutor.H"
#include "devicelduMatrix.H"

// * * * * * * * * * * * * Public Member Functions * * * * * * * * * * * * * //

void Foam::cpulduMatrixExecutor::computeSumADiag
(
    const devicelduMatrix& matrix,
    deviceField<scalar>& sumA
) const
{
    const label nCells = matrix.mesh().nCells();
    const deviceField<scalar>& diag = matrix.diag();
    for (int celli = 0; celli < nCells; ++celli)
    {
        sumA[celli] = diag[celli];
    }
    return;
}

void Foam::cpulduMatrixExecutor::computeSumAOffDiag
(
    const devicelduMatrix& matrix,
    deviceField<scalar>& sumA
) const
{
    const label nFaces = matrix.mesh().nInternalFaces();
    const deviceField<label>& owner = matrix.mesh().owner();
    const deviceField<label>& neighbour = matrix.mesh().neighbour();
    const deviceField<scalar>& upper = matrix.upper();
    const deviceField<scalar>& lower = matrix.lower();
    for (int facei = 0; facei < nFaces; ++facei)
    {
        sumA[owner[facei]] += upper[facei];
        sumA[neighbour[facei]] += lower[facei];
    }
    return;
}

void Foam::cpulduMatrixExecutor::computeSumAInterfaces
(
    const devicelduMatrix& matrix,
    const label patchi,
    const deviceField<scalar>& pCoeffs,
    deviceField<scalar>& sumA
) const
{
    const label beginFace = matrix.mesh().boundaryMesh()[patchi].begin();
    const label patchSize = matrix.mesh().boundaryMesh()[patchi].size();
    const deviceField<label>& owner = matrix.mesh().owner();
    for(int facei = 0; facei < patchSize; ++facei)
    {
        sumA[owner[facei + beginFace]] -= pCoeffs[facei];
    }
    return;
}

void Foam::cpulduMatrixExecutor::computeAmulDiag
(
    const devicelduMatrix& matrix,
    const deviceField<scalar>& psi,
    deviceField<scalar>& Apsi
) const
{
    const label nCells = matrix.mesh().nCells();
    const deviceField<scalar>& diag = matrix.diag();
    for (int celli = 0; celli < nCells; ++celli)
    {
        Apsi[celli] = diag[celli]*psi[celli];
    }
    return;
}

void Foam::cpulduMatrixExecutor::computeAmulOffDiag
(
    const devicelduMatrix& matrix,
    const deviceField<scalar>& psi,
    deviceField<scalar>& Apsi
) const
{
    const label nFaces = matrix.mesh().nInternalFaces();
    const deviceField<label>& owner = matrix.mesh().owner();
    const deviceField<label>& neighbour = matrix.mesh().neighbour();
    const deviceField<scalar>& upper = matrix.upper();
    const deviceField<scalar>& lower = matrix.lower();
    for (int facei = 0; facei < nFaces; ++facei)
    {
        Apsi[owner[facei]] += upper[facei]*psi[neighbour[facei]];
        Apsi[neighbour[facei]] += lower[facei]*psi[owner[facei]];
    }
    return;
}

void Foam::cpulduMatrixExecutor::computeTmulOffDiag
(
    const devicelduMatrix& matrix,
    const deviceField<scalar>& psi,
    deviceField<scalar>& Apsi
) const
{
    const label nFaces = matrix.mesh().nInternalFaces();
    const deviceField<label>& owner = matrix.mesh().owner();
    const deviceField<label>& neighbour = matrix.mesh().neighbour();
    const deviceField<scalar>& upper = matrix.upper();
    const deviceField<scalar>& lower = matrix.lower();
    for (int facei = 0; facei < nFaces; ++facei)
    {
        Apsi[owner[facei]] += lower[facei]*psi[neighbour[facei]];
        Apsi[neighbour[facei]] += upper[facei]*psi[owner[facei]];
    }
    return;
}

void Foam::cpulduMatrixExecutor::computeNormFactor
(
    const label size,
    const deviceField<scalar>& Apsi,
    const deviceField<scalar>& tmpField,
    const deviceField<scalar>& source,
    deviceField<scalar>& temp
) const
{
    for (int celli = 0; celli < size; ++celli)
    {
        temp[0] += std::abs(Apsi[celli]   - tmpField[celli]);
        temp[0] += std::abs(source[celli] - tmpField[celli]);
    }
    return;
}

template<class Type>
void Foam::cpulduMatrixExecutor::computeH
(
    const devicelduMatrix& matrix,
    const deviceField<Type>& psi,
    deviceField<Type>& Hpsi
) const
{
    const label nInternalFaces = matrix.mesh().nInternalFaces();
    const deviceField<label>& u = matrix.mesh().neighbour();
    const deviceField<label>& l = matrix.mesh().owner();
    const deviceField<scalar>& lower = matrix.lower();
    const deviceField<scalar>& upper = matrix.upper();
    for (label facei = 0; facei < nInternalFaces; facei++)
    {
        Hpsi[u[facei]] -= lower[facei]*psi[l[facei]];
        Hpsi[l[facei]] -= upper[facei]*psi[u[facei]];
    }
    return;
}

template<class Type>
void Foam::cpulduMatrixExecutor::computeFaceH
(
    const devicelduMatrix& matrix,
    const deviceField<Type>& psi,
    deviceField<Type>& faceHpsi
) const
{
    const label nInternalFaces = matrix.mesh().nInternalFaces();
    const deviceField<label>& u = matrix.mesh().neighbour();
    const deviceField<label>& l = matrix.mesh().owner();
    const deviceField<scalar>& lower = matrix.lower();
    const deviceField<scalar>& upper = matrix.upper();
    for (label facei = 0; facei < nInternalFaces; ++facei)
    {
        faceHpsi[facei] =
            upper[facei]*psi[u[facei]]
            - lower[facei]*psi[l[facei]];
    }
    return;
}

// * * * * * * * * * * * * * Explicit instantiations  * * * * * * * * * * * //

#define makecudalduMatrixExecutor(Type)                                \
    template void Foam::cpulduMatrixExecutor::computeH<Foam::Type>     \
    (                                                                  \
        const devicelduMatrix& matrix,                                 \
        const deviceField<Type>& psi,                                  \
        deviceField<Type>& Hpsi                                        \
    ) const;                                                           \
    template void Foam::cpulduMatrixExecutor::computeFaceH<Foam::Type> \
    (                                                                  \
        const devicelduMatrix& matrix,                                 \
        const deviceField<Type>& psi,                                  \
        deviceField<Type>& faceHpsi                                    \
    ) const;

makecudalduMatrixExecutor(scalar)
makecudalduMatrixExecutor(vector)

// ************************************************************************* //


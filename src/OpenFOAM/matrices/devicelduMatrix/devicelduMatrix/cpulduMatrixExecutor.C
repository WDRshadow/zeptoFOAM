/*---------------------------------------------------------------------------*\
-------------------------------------------------------------------------------
    Copyright (C) 2023-2024 CINECA
    Copyright (C) 2011-2017 OpenFOAM Foundation
    Copyright (C) 2019-2021 OpenCFD Ltd.
-------------------------------------------------------------------------------
License
    This file is part of zeptoFOAM.

    zeptoFOAM is free software: you can redistribute it and/or modify
    it under the terms of the GNU General Public License as published by
    the Free Software Foundation, either version 3 of the License, or
    (at your option) any later version.

    zeptoFOAM is distributed in the hope that it will be useful, but
    WITHOUT ANY WARRANTY; without even the implied warranty of MERCHANTABILITY
    or FITNESS FOR A PARTICULAR PURPOSE.  See the GNU General Public License
    for more details.

    You should have received a copy of the GNU General Public License
    along with zeptoFOAM.
    If not, see <http://www.gnu.org/licenses/>.

\*---------------------------------------------------------------------------*/

#include "cpulduMatrixExecutor.H"
#include "devicelduMatrix.H"

// * * * * * * * * * * * * Public Member Functions * * * * * * * * * * * * * //

void Foam::cpulduMatrixExecutor::computeSumDiag
(
    const devicelduMatrix& matrix,
    deviceField<scalar>& diag
) const
{
    scalar* const __restrict__ diagPtr = diag.begin();

    const label* const __restrict__ uPtr = matrix.mesh().neighbour().begin();
    const label* const __restrict__ lPtr = matrix.mesh().owner().begin();

    const scalar* const __restrict__ lowerPtr = matrix.lower().begin();
    const scalar* const __restrict__ upperPtr = matrix.upper().begin();

    const label nFaces = matrix.mesh().nInternalFaces();

    for (label facei=0; facei<nFaces; ++facei)
    {
        diagPtr[uPtr[facei]] += lowerPtr[facei];
        diagPtr[lPtr[facei]] += upperPtr[facei];
    }
}

void Foam::cpulduMatrixExecutor::computeNegSumDiag
(
    const devicelduMatrix& matrix,
    deviceField<scalar>& diag
) const
{
    scalar* const __restrict__ diagPtr = diag.begin();

    const label* const __restrict__ uPtr = matrix.mesh().neighbour().begin();
    const label* const __restrict__ lPtr = matrix.mesh().owner().begin();

    const scalar* const __restrict__ lowerPtr = matrix.lower().begin();
    const scalar* const __restrict__ upperPtr = matrix.upper().begin();

    const label nFaces = matrix.mesh().nInternalFaces();

    for (label facei=0; facei<nFaces; ++facei)
    {
        diagPtr[uPtr[facei]] -= lowerPtr[facei];
        diagPtr[lPtr[facei]] -= upperPtr[facei];
    }
}

void Foam::cpulduMatrixExecutor::computeSumMagOffDiag
(
    const devicelduMatrix& matrix,
    deviceField<scalar>& sumOff
) const
{
    scalar* const __restrict__ sumOffPtr = sumOff.begin();

    const label* const __restrict__ uPtr = matrix.mesh().neighbour().begin();
    const label* const __restrict__ lPtr = matrix.mesh().owner().begin();

    const scalar* const __restrict__ lowerPtr = matrix.lower().begin();
    const scalar* const __restrict__ upperPtr = matrix.upper().begin();

    const label nFaces = matrix.mesh().nInternalFaces();

    for (label facei=0; facei<nFaces; ++facei)
    {
        sumOffPtr[uPtr[facei]] += mag(lowerPtr[facei]);
        sumOffPtr[lPtr[facei]] += mag(upperPtr[facei]);
    }
}

void Foam::cpulduMatrixExecutor::computeSumAInterfaces
(
    const devicelduMatrix& matrix,
    const label patchi,
    const deviceField<scalar>& pCoeffs,
    deviceField<scalar>& sumA
) const
{
    scalar* const __restrict__ sumAPtr = sumA.begin();

    const label*  const __restrict__ paPtr = matrix.mesh().owner().begin();
    const scalar* const __restrict__ pCoeffsPtr = pCoeffs.begin();

    const label beginFace = matrix.mesh().boundaryMesh()[patchi].begin();
    const label patchSize = matrix.mesh().boundaryMesh()[patchi].size();

    for(int facei = 0; facei < patchSize; ++facei)
    {
        sumAPtr[paPtr[facei + beginFace]] -= pCoeffsPtr[facei];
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
    scalar* const __restrict__  ApsiPtr = Apsi.begin();

    const scalar* const __restrict__  psiPtr = psi.begin();

    const scalar* const __restrict__ diagPtr = matrix.diag().begin();

    const label nCells = matrix.mesh().nCells();

    for (int celli = 0; celli < nCells; ++celli)
    {
        ApsiPtr[celli] = diagPtr[celli]*psiPtr[celli];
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
    scalar* const __restrict__  ApsiPtr = Apsi.begin();

    const scalar* const __restrict__ psiPtr = psi.begin();

    const label*  const __restrict__ uPtr = matrix.mesh().neighbour().begin();
    const label*  const __restrict__ lPtr = matrix.mesh().owner().begin();

    const scalar* const __restrict__ upperPtr = matrix.upper().begin();
    const scalar* const __restrict__ lowerPtr = matrix.lower().begin();

    const label nFaces = matrix.mesh().nInternalFaces();

    for (int facei = 0; facei < nFaces; ++facei)
    {
        ApsiPtr[uPtr[facei]] += lowerPtr[facei]*psiPtr[lPtr[facei]];
        ApsiPtr[lPtr[facei]] += upperPtr[facei]*psiPtr[uPtr[facei]];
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
    scalar* const __restrict__  ApsiPtr = Apsi.begin();

    const scalar* const __restrict__ psiPtr = psi.begin();

    const label*  const __restrict__ uPtr = matrix.mesh().neighbour().begin();
    const label*  const __restrict__ lPtr = matrix.mesh().owner().begin();

    const scalar* const __restrict__ upperPtr = matrix.upper().begin();
    const scalar* const __restrict__ lowerPtr = matrix.lower().begin();

    const label nFaces = matrix.mesh().nInternalFaces();

    for (int facei = 0; facei < nFaces; ++facei)
    {
        ApsiPtr[uPtr[facei]] += upperPtr[facei]*psiPtr[lPtr[facei]];
        ApsiPtr[lPtr[facei]] += lowerPtr[facei]*psiPtr[uPtr[facei]];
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
    scalar* const __restrict__ tempPtr = temp.begin();
    const scalar* const __restrict__  ApsiPtr = Apsi.begin();
    const scalar* const __restrict__ tmpFieldPtr = tmpField.begin();
    const scalar* const __restrict__ sourcePtr = source.begin();

    for (int celli = 0; celli < size; ++celli)
    {
        tempPtr[0] += std::abs(ApsiPtr[celli]   - tmpFieldPtr[celli]);
        tempPtr[0] += std::abs(sourcePtr[celli] - tmpFieldPtr[celli]);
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
    Type* const __restrict__ HpsiPtr = Hpsi.begin();

    const Type* const __restrict__ psiPtr = psi.begin();

    const label* const __restrict__ uPtr = matrix.mesh().neighbour().begin();
    const label* const __restrict__ lPtr = matrix.mesh().owner().begin();

    const scalar* const __restrict__ lowerPtr = matrix.lower().begin();
    const scalar* const __restrict__ upperPtr = matrix.upper().begin();

    const label nFaces = matrix.mesh().nInternalFaces();

    for (label facei = 0; facei < nFaces; facei++)
    {
        HpsiPtr[uPtr[facei]] -= lowerPtr[facei]*psiPtr[lPtr[facei]];
        HpsiPtr[lPtr[facei]] -= upperPtr[facei]*psiPtr[uPtr[facei]];
    }

    return;
}

void Foam::cpulduMatrixExecutor::computeH1
(
    const devicelduMatrix& matrix,
    deviceField<scalar>& H1
) const
{
        scalar* const  __restrict__ H1Ptr = H1.begin();

        const label* const __restrict__ uPtr = matrix.mesh().neighbour().begin();
        const label* const __restrict__ lPtr = matrix.mesh().owner().begin();

        const scalar* const __restrict__ lowerPtr = matrix.lower().begin();
        const scalar* const __restrict__ upperPtr = matrix.upper().begin();

        const label nFaces = matrix.mesh().nInternalFaces();

        for (label facei = 0; facei < nFaces; facei++)
        {
            H1Ptr[uPtr[facei]] -= lowerPtr[facei];
            H1Ptr[lPtr[facei]] -= upperPtr[facei];
        }
}

template<class Type>
void Foam::cpulduMatrixExecutor::computeFaceH
(
    const devicelduMatrix& matrix,
    const deviceField<Type>& psi,
    deviceField<Type>& faceHpsi
) const
{
    Type* const __restrict__ faceHpsiPtr = faceHpsi.begin();

    const Type* const __restrict__ psiPtr = psi.begin();

    const label* const __restrict__ uPtr = matrix.mesh().neighbour().begin();
    const label* const __restrict__ lPtr = matrix.mesh().owner().begin();

    const scalar* const __restrict__ lowerPtr = matrix.lower().begin();
    const scalar* const __restrict__ upperPtr = matrix.upper().begin();

    const label nFaces = matrix.mesh().nInternalFaces();

    for (label facei = 0; facei < nFaces; ++facei)
    {
        faceHpsiPtr[facei] =
            upperPtr[facei]*psiPtr[uPtr[facei]]
            - lowerPtr[facei]*psiPtr[lPtr[facei]];
    }

    return;
}

// * * * * * * * * * * * * * Explicit instantiations  * * * * * * * * * * * //

#define makecpulduMatrixExecutor(Type)                                 \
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

makecpulduMatrixExecutor(scalar)
makecpulduMatrixExecutor(vector)

// ************************************************************************* //


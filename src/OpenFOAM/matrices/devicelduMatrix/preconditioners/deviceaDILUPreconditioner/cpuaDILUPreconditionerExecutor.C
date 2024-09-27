/*---------------------------------------------------------------------------*-------------------------------------------------------------------------------
    Copyright (C) 2023-2024 CINECA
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

#include "cpuaDILUPreconditionerExecutor.H"
#include "deviceaDILUPreconditioner.H"

// * * * * * * * * * * * * Public Member Functions * * * * * * * * * * * * * //

void Foam::cpuaDILUPreconditionerExecutor::calcReciprocalDExecutor
(
    const deviceList<label>& upperAddr,
    const deviceList<label>& lowerAddr,
    const deviceField<scalar>& upper,
    const deviceField<scalar>& lower,
    const deviceField<scalar>& rD,
    deviceField<scalar>& rDTmp
) const
{
    const label* const __restrict__ uPtr = upperAddr.cdata();
    const label* const __restrict__ lPtr = lowerAddr.cdata();

    const scalar* const __restrict__ upperPtr = upper.begin();
    const scalar* const __restrict__ lowerPtr = lower.begin();

    const scalar* const __restrict__ rDPtr = rD.begin();
    scalar* const __restrict__ rDTmpPtr = rDTmp.begin();

    label nFaces = upper.size();

    for (label face=0; face<nFaces; face++)
    {
        rDTmpPtr[uPtr[face]] -= upperPtr[face]*lowerPtr[face]/rDPtr[lPtr[face]];
    }

    return;
}

void Foam::cpuaDILUPreconditionerExecutor::aDILUPreconditionExecutor
(
    const deviceList<label>& selfAddr,
    const deviceList<label>& leftAddr,
    const deviceField<scalar>& mat,
    const deviceField<scalar>& w,
    const deviceField<scalar>& rD,
    deviceField<scalar>& wTmp
) const
{
    const label* const __restrict__ selfPtr = selfAddr.cdata();
    const label* const __restrict__ leftPtr = leftAddr.cdata();

    const scalar* const __restrict__ matPtr = mat.begin();

    const scalar* __restrict__ wPtr = w.begin();
    const scalar* __restrict__ rDPtr = rD.begin();
    scalar* const __restrict__ wTmpPtr = wTmp.begin();

    const label nFaces = mat.size();

    for (label face=0; face<nFaces; face++)
    {
        wTmpPtr[selfPtr[face]] -=
            rDPtr[selfPtr[face]]*matPtr[face]*wPtr[leftPtr[face]];
    }

    return;
}

void Foam::cpuaDILUPreconditionerExecutor::aDILUPreconditionOrderedExecutor
(
    const deviceList<label>& selfAddr,
    const deviceList<label>& leftAddr,
    const deviceList<label>& faceAddr,
    const deviceField<scalar>& mat,
    const deviceField<scalar>& w,
    const deviceField<scalar>& rD,
    deviceField<scalar>& wTmp
) const
{
    const label* const __restrict__ selfPtr = selfAddr.cdata();
    const label* const __restrict__ leftPtr = leftAddr.cdata();

    const scalar* const __restrict__ matPtr = mat.begin();

    const scalar* __restrict__ wPtr = w.begin();
    const scalar* __restrict__ rDPtr = rD.begin();
    scalar* const __restrict__ wTmpPtr = wTmp.begin();

    const label nFaces = mat.size();

    for (label face=0; face<nFaces; face++)
    {
        const label sface = faceAddr[face];
        wTmpPtr[selfPtr[sface]] -=
            rDPtr[selfPtr[sface]]*matPtr[sface]*wPtr[leftPtr[sface]];
    }

    return;
}

// * * * * * * * * * * * * * Explicit instantiations  * * * * * * * * * * * //

// ************************************************************************* //


/*---------------------------------------------------------------------------*\
-------------------------------------------------------------------------------
    Copyright (C) 2023-2024 CINECA
    Copyright (C) 2011-2016 OpenFOAM Foundation
    Copyright (C) 2018-2021 OpenCFD Ltd.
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

#include "cpuCellLimitedGradExecutor.H"

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

namespace Foam
{

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

namespace fv
{

// * * * * * * * * * * * *  Public Member Functions * * * * * * * * * * * *  //

void cpuCellLimitedGradExecutor::limitGradient
(
    const deviceField<vector>& limiter,
    deviceField<tensor>& gIf
) const
{
    for(label celli=0; celli<limiter.size(); ++celli)
    {
        gIf[celli] = tensor
        (
            cmptMultiply(limiter[celli], gIf[celli].x()),
            cmptMultiply(limiter[celli], gIf[celli].y()),
            cmptMultiply(limiter[celli], gIf[celli].z())
        );
    }
}

template <class Type>
void cpuCellLimitedGradExecutor::computeMaxMinVsfInternal
(
    const label nFaces,
    const deviceField<label>& owner,
    const deviceField<label>& neighbour,
    const deviceField<Type>& vsf,
    deviceField<Type>& maxVsf,
    deviceField<Type>& minVsf
) const
{
    for(label facei=0; facei<nFaces; ++facei)
    {
        const label own = owner[facei];
        const label nei = neighbour[facei];

        const Type& vsfOwn = vsf[own];
        const Type& vsfNei = vsf[nei];

        maxVsf[own] = max(maxVsf[own], vsfNei);
        minVsf[own] = min(minVsf[own], vsfNei);

        maxVsf[nei] = max(maxVsf[nei], vsfOwn);
        minVsf[nei] = min(minVsf[nei], vsfOwn);
    }
}

template <class Type>
void cpuCellLimitedGradExecutor::computeMaxMinVsfBoundary
(
    const label beginFace,
    const label nPatchFaces,
    const deviceField<label>& owner,
    const deviceField<Type>& psfNei,
    deviceField<Type>& maxVsf,
    deviceField<Type>& minVsf
) const
{
    for(label facei=0; facei<nPatchFaces; ++facei)
    {
        const label own = owner[beginFace + facei];
        const Type& vsfNei = psfNei[facei];

        maxVsf[own] = max(maxVsf[own], vsfNei);
        minVsf[own] = min(minVsf[own], vsfNei);
    }
}

template <class Type>
void cpuCellLimitedGradExecutor::limitFaceInternal
(
    const label nInternalFaces,
    const deviceField<label>& owner,
    const deviceField<label>& neighbour,
    const deviceField<vector>& Cf,
    const deviceField<vector>& C,
    const deviceField<Type>& maxVsf,
    const deviceField<Type>& minVsf,
    const deviceField<typename outerProduct<vector, Type>::type>& g,
    deviceField<Type>& limiter
) const
{
    for(label facei=0; facei<nInternalFaces; ++facei)
    {
        const label own = owner[facei];
        const label nei = neighbour[facei];

        // owner side
        limitFace
        (
            limiter[own],
            maxVsf[own],
            minVsf[own],
            (Cf[facei] - C[own]) & g[own]
        );

        // neighbour side
        limitFace
        (
            limiter[nei],
            maxVsf[nei],
            minVsf[nei],
            (Cf[facei] - C[nei]) & g[nei]
        );
    }
}

template <class Type>
void cpuCellLimitedGradExecutor::limitFaceBoundary
(
    const label beginFace,
    const label nPatchFaces,
    const deviceField<label>& owner,
    const deviceField<vector>& pCf,
    const deviceField<vector>& C,
    const deviceField<Type>& maxVsf,
    const deviceField<Type>& minVsf,
    const deviceField<typename outerProduct<vector, Type>::type>& g,
    deviceField<Type>& limiter
) const
{
    for(label facei=0; facei<nPatchFaces; ++facei)
    {
        const label own = owner[beginFace + facei];

        limitFace
        (
            limiter[own],
            maxVsf[own],
            minVsf[own],
            ((pCf[facei] - C[own]) & g[own])
        );
    }
}

// * * * * * * * * * * * *  Explicit instantiations * * * * * * * * * * * *  //

#define makecpuCellLimitedGradExecutor(Type)                             \
    template void cpuCellLimitedGradExecutor::computeMaxMinVsfInternal   \
    (                                                                    \
        const label nFaces,                                              \
        const deviceField<label>& owner,                                 \
        const deviceField<label>& neighbour,                             \
        const deviceField<Type>& vsf,                                    \
        deviceField<Type>& maxVsf,                                       \
        deviceField<Type>& minVsf                                        \
    ) const;                                                             \
    template void cpuCellLimitedGradExecutor::computeMaxMinVsfBoundary   \
    (                                                                    \
        const label beginFace,                                           \
        const label nPatchFaces,                                         \
        const deviceField<label>& owner,                                 \
        const deviceField<Type>& psfNei,                                 \
        deviceField<Type>& maxVsf,                                       \
        deviceField<Type>& minVsf                                        \
    ) const;                                                             \
    template void cpuCellLimitedGradExecutor::limitFaceInternal          \
    (                                                                    \
        const label nInternalFaces,                                      \
        const deviceField<label>& owner,                                 \
        const deviceField<label>& neighbour,                             \
        const deviceField<vector>& Cf,                                   \
        const deviceField<vector>& C,                                    \
        const deviceField<Type>& maxVsf,                                 \
        const deviceField<Type>& minVsf,                                 \
        const deviceField<typename outerProduct<vector, Type>::type>& g, \
        deviceField<Type>& limiter                                       \
    ) const;                                                             \
    template void cpuCellLimitedGradExecutor::limitFaceBoundary          \
    (                                                                    \
        const label beginFace,                                           \
        const label nPatchFaces,                                         \
        const deviceField<label>& owner,                                 \
        const deviceField<vector>& pCf,                                  \
        const deviceField<vector>& C,                                    \
        const deviceField<Type>& maxVsf,                                 \
        const deviceField<Type>& minVsf,                                 \
        const deviceField<typename outerProduct<vector, Type>::type>& g, \
        deviceField<Type>& limiter                                       \
    ) const;

makecpuCellLimitedGradExecutor(scalar)
makecpuCellLimitedGradExecutor(vector)

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

} // End namespace fv

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

} // End namespace Foam

// ************************************************************************* //


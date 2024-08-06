/*---------------------------------------------------------------------------*\
-------------------------------------------------------------------------------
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

Class
    cpuCellLimitedGradExecutor

Description
    cpu visitor of the deviceCellLimitedGrad class

SourceFiles
    cpuCellLimitedGradExecutor.H
    cpuCellLimitedGradExecutor.C
*/

#ifndef cpu_CellLimitedGrad_Executor_H
#define cpu_CellLimitedGrad_Executor_H

#include "deviceField.H"
#include "typeInfo.H"

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

namespace Foam
{

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

namespace fv
{

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

// Forward Declarations

class cpuCellLimitedGradExecutor
{
public:

    cpuCellLimitedGradExecutor() {};

    ~cpuCellLimitedGradExecutor() {};

    void limitGradient
    (
        const deviceField<vector>& limiter,
        deviceField<tensor>& gIf
    ) const;

    template <class Type>
    void computeMaxMinVsfInternal
    (
        const label nFaces,
        const deviceField<label>& owner,
        const deviceField<label>& neighbour,
        const deviceField<Type>& vsf,
        deviceField<Type>& maxVsf,
        deviceField<Type>& minVsf
    ) const;

    template <class Type>
    void computeMaxMinVsfBoundary
    (
        const label beginFace,
        const label nPatchFaces,
        const deviceField<label>& owner,
        const deviceField<Type>& psfNei,
        deviceField<Type>& maxVsf,
        deviceField<Type>& minVsf
    ) const;

    template <class Type>
    void limitFaceInternal
    (
        const label nFaces,
        const deviceField<label>& owner,
        const deviceField<label>& neighbour,
        const deviceField<vector>& Cf,
        const deviceField<vector>& C,
        const deviceField<Type>& maxVsf,
        const deviceField<Type>& minVsf,
        const deviceField<typename outerProduct<vector, Type>::type>& g,
        deviceField<Type>& limiter
    ) const;

    template <class Type>
    void limitFaceBoundary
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
    ) const;

    inline void limitFaceCmpt
    (
        scalar& limiter,
        const scalar maxDelta,
        const scalar minDelta,
        const scalar extrapolate
    ) const;

    template<class Type>
    inline void limitFace
    (
        Type& limiter,
        const Type& maxDelta,
        const Type& minDelta,
        const Type& extrapolate
    ) const;

};

// * * * * * * * * * * * * Inline Member Function  * * * * * * * * * * * * * //

inline void cpuCellLimitedGradExecutor::limitFaceCmpt
(
    scalar& limiter,
    const scalar maxDelta,
    const scalar minDelta,
    const scalar extrapolate
) const
{
    scalar r = 1;

    if (extrapolate > SMALL)
    {
        r = maxDelta/extrapolate;
    }
    else if (extrapolate < -SMALL)
    {
        r = minDelta/extrapolate;
    }
    else
    {
        return;
    }

    // min-mod (unique option)
    limiter = min(limiter, min(r, 1));
}

template<class Type>
inline void cpuCellLimitedGradExecutor::limitFace
(
    Type& limiter,
    const Type& maxDelta,
    const Type& minDelta,
    const Type& extrapolate
) const
{
    for (direction cmpt=0; cmpt<pTraits<Type>::nComponents; ++cmpt)
    {
        limitFaceCmpt
        (
            setComponent(limiter, cmpt),
            component(maxDelta, cmpt),
            component(minDelta, cmpt),
            component(extrapolate, cmpt)
        );
    }
}

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

} // End namespace fv

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

} // End namespace Foam

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

#endif

// ************************************************************************* //


/*---------------------------------------------------------------------------*\
-------------------------------------------------------------------------------
    Copyright (C) 2011-2016 OpenFOAM Foundation
    Copyright (C) 2021 OpenCFD Ltd.
    Copyright (C) 2023-2024 Cineca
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

#include "cpuLimitedSnGradExecutor.H"
#include "deviceLimitedSnGrad.H"

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

namespace Foam
{

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

namespace fv
{

// * * * * * * * * * * * *  Public Member Functions * * * * * * * * * * * *  //

template<class Type>
void cpuLimitedSnGradExecutor::computeLimiterExecutor
(
    const scalar limitCoeff,
    const deviceGeometricField<Type, fvsPatchField, surfaceMesh>& vfSnGrad,
    const deviceGeometricField<Type, fvsPatchField, surfaceMesh>& corr,
    deviceSurfaceScalarField& limiter
) const
{

    // Internal field
    const Type * const __restrict__ ivfSnGradPtr = vfSnGrad.internalField().cdata();
    const Type * const __restrict__ icorrPtr = corr.internalField().cdata();
    scalar * const __restrict__ ilimiterPtr = limiter.internalField().data();
    const label nInternalFaces = limiter.internalField().size();

    for (label facei = 0; facei < nInternalFaces; ++facei)
    {
        ilimiterPtr[facei] = Foam::min
        (
            limitCoeff
            *mag(ivfSnGradPtr[facei])
            /(
                (1.0 - limitCoeff)*mag(icorrPtr[facei])
                + SMALL
            ),
            ilimiterPtr[facei]
        );
    }

    // Patches
    const label nPatches = limiter.boundaryField().numPatches();
    for (label patchi = 0; patchi < nPatches; ++patchi)
    {
        const Type * const __restrict__ pvfSnGradPtr = vfSnGrad.boundaryField()[patchi].cdata();
        const Type * const __restrict__ pcorrPtr = corr.boundaryField()[patchi].cdata();
        scalar * const __restrict__ plimiterPtr = limiter.boundaryField()[patchi].data();
        const label nPatchFaces = limiter.boundaryField()[patchi].size();

        for (label facei = 0; facei < nPatchFaces; ++facei)
        {
            plimiterPtr[facei] = Foam::min
            (
                limitCoeff
                *mag(pvfSnGradPtr[facei])
                /(
                    (1.0 - limitCoeff)*mag(pcorrPtr[facei])
                    + SMALL
                ),
                plimiterPtr[facei]
            );
        }
    }

    return;
}

// * * * * * * * * * * * * * Explicit instantiations  * * * * * * * * * * * //

#define makeCpuLimitedSnGradExecutor(Type)                                      \
    template void cpuLimitedSnGradExecutor::computeLimiterExecutor<Type>        \
    (                                                                           \
        const scalar limitCoeff,                                                \
        const deviceGeometricField<Type, fvsPatchField, surfaceMesh>& vfSnGrad, \
        const deviceGeometricField<Type, fvsPatchField, surfaceMesh>& corr,     \
        deviceSurfaceScalarField& limiter                                       \
    ) const;

makeCpuLimitedSnGradExecutor(scalar);
makeCpuLimitedSnGradExecutor(vector);

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

} // End namespace fv

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

} // End namespace Foam

// ************************************************************************* //


/*---------------------------------------------------------------------------*\
-------------------------------------------------------------------------------
    Copyright (C) 2011 OpenFOAM Foundation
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

#include "cpuSnGradSchemeExecutor.H"
#include "deviceSnGradScheme.H"

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

namespace Foam
{

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

namespace fv
{

// * * * * * * * * * * * *  Public Member Functions * * * * * * * * * * * *  //

// Compute snGrad
template<class Type>
void cpuSnGradSchemeExecutor::snGradInternalFieldExecutor
(
    const label nInternalFaces,
    const deviceList<label>& owner,
    const deviceList<label>& neighbour,
    const deviceField<scalar>& deltaCoeffs,
    const deviceField<Type>& vfi,
    deviceField<Type>& ssfi
) const
{
    for (label facei = 0; facei < nInternalFaces; ++facei)
    {
        ssfi[facei] = deltaCoeffs[facei]*(vfi[neighbour[facei]] - vfi[owner[facei]]);
    }
    return;
}

// * * * * * * * * * * * * * Explicit instantiations  * * * * * * * * * * * //

#define makeCpuSnGradSchemeExecutor(T)          \
    template void cpuSnGradSchemeExecutor       \
        ::snGradInternalFieldExecutor<T>        \
    (                                           \
        const label nInternalFaces,             \
        const deviceList<label>& owner,         \
        const deviceList<label>& neighbour,     \
        const deviceField<scalar>& deltaCoeffs, \
        const deviceField<T>& vfi,              \
        deviceField<T>& ssfi                    \
    ) const;

makeCpuSnGradSchemeExecutor(scalar);
makeCpuSnGradSchemeExecutor(vector);

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

} // End namespace fv

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

} // End namespace Foam

// ************************************************************************* //

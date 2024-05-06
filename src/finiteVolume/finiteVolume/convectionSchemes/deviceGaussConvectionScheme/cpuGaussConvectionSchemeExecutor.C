/*---------------------------------------------------------------------------*  =========                 |
  \      /  F ield         | OpenFOAM: The Open Source CFD Toolbox
   \    /   O peration     |
    \  /    A nd           | www.openfoam.com
     \/     M anipulation  |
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

#include "cpuGaussConvectionSchemeExecutor.H"

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

namespace Foam
{

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

namespace fv
{

// * * * * * * * * * * * * Public Member Functions * * * * * * * * * * * * * //

void cpuGaussConvectionSchemeExecutor::fvmGaussDivInternal
(
    const label nIntFaces,
    const deviceField<label>& owner,
    const deviceField<label>& neighbour,
    const deviceField<scalar>& iweights,
    const deviceField<scalar>& ifaceFlux,
    deviceField<scalar>& diag,
    deviceField<scalar>& upper,
    deviceField<scalar>& lower
) const
{
    for(label facei = 0; facei < nIntFaces; ++facei)
    {
        lower[facei] = -iweights[facei]*ifaceFlux[facei];
        upper[facei] = lower[facei] + ifaceFlux[facei];
        diag[owner[facei]]    -= lower[facei];
        diag[neighbour[facei]] -= upper[facei];
    }
    return;
}

template<class Type>
void cpuGaussConvectionSchemeExecutor::fvmGaussDivBoundary
(
    const label nPatchFaces,
    const deviceField<label>& owner,
    const deviceField<scalar>& bfaceFlux,
    const deviceField<Type>& valueInternalCoeffs,
    const deviceField<Type>& valueBoundaryCoeffs,
    deviceField<Type>& internalCoeffs,
    deviceField<Type>& boundaryCoeffs
) const
{
    for(int facei = 0; facei < nPatchFaces; ++facei)
    {
        internalCoeffs[facei] =  bfaceFlux[facei] * valueInternalCoeffs[facei];
        boundaryCoeffs[facei] = -bfaceFlux[facei] * valueBoundaryCoeffs[facei];
    }
    return;
}

// * * * * * * * * * * * * * Explicit instantiations  * * * * * * * * * * * //

#define makefvmCpuGaussDivExecutor(Type)                             \
    template                                                         \
    void cpuGaussConvectionSchemeExecutor::fvmGaussDivBoundary<Type> \
    (                                                                \
        const label nPatchFaces,                                     \
        const deviceField<label>& owner,                             \
        const deviceField<scalar>& bfaceFlux,                        \
        const deviceField<Type>& valueInternalCoeffs,                \
        const deviceField<Type>& valueBoundaryCoeffs,                \
        deviceField<Type>& internalCoeffs,                           \
        deviceField<Type>& boundaryCoeffs                            \
    ) const;

makefvmCpuGaussDivExecutor(scalar)
makefvmCpuGaussDivExecutor(vector)
makefvmCpuGaussDivExecutor(tensor)

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

} // End namespace fv

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

} // End namespace Foam

// ************************************************************************* //


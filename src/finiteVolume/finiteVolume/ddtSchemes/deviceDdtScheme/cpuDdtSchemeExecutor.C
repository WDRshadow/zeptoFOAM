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

#include "cpuDdtSchemeExecutor.H"

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

namespace Foam
{

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

namespace fv
{

// * * * * * * * * * * * * Public Member Functions * * * * * * * * * * * * * //

template<class Type>
void cpuDdtSchemeExecutor::fvcDdtPhiCoeff
(
    const label nFaces,
    const deviceField<Type>& phi,
    const deviceField<Type>& phiCorr,
    deviceField<scalar>& ddtCouplingCoeff
) const
{
    for (label facei = 0; facei < nFaces; ++facei)
    {
        ddtCouplingCoeff[facei] -= min
        (
            mag(phiCorr[facei])/(mag(phi[facei]) + SMALL),
            scalar(1)
        );
    }
    return;
}

// * * * * * * * * * * * * * Explicit instantiations  * * * * * * * * * * * //

#define makecpuDdtSchemeExecutor(Type)                       \
    template void cpuDdtSchemeExecutor::fvcDdtPhiCoeff<Type> \
    (                                                        \
        const label nFaces,                                  \
        const deviceField<Type>& phi,                        \
        const deviceField<Type>& phiCorr,                    \
        deviceField<scalar>& ddtCouplingCoeff                \
    ) const;

makecpuDdtSchemeExecutor(scalar);
makecpuDdtSchemeExecutor(vector);

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

} // End namespace fv

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

} // End namespace Foam

// ************************************************************************* //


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

#include "cpufvcSurfaceIntegrateExecutor.H"

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

namespace Foam
{

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

namespace devicefvc
{

// * * * * * * * * * * * * Public Member Functions * * * * * * * * * * * * * //

template<class Type>
void cpufvcSurfaceIntegrateExecutor::fvcSurfaceIntegrateInternal
(
    const label nInternalFaces,
    const deviceField<label>& owner,
    const deviceField<label>& neighbour,
    const deviceField<Type>& ssfi,
    deviceField<Type>& vfi
) const
{
    for (label facei = 0; facei < nInternalFaces; ++facei)
    {
        vfi[owner[facei]] += ssfi[facei];
        vfi[neighbour[facei]] -= ssfi[facei];
    }
    return;
}

template<class Type>
void cpufvcSurfaceIntegrateExecutor::fvcSurfaceIntegrateBoundary
(
    const label beginFace,
    const label patchSize,
    const deviceField<label>& owner,
    const deviceField<Type>& bssf,
    deviceField<Type>& vfi
) const
{
    for(label facei = 0; facei < patchSize; ++facei)
    {
        vfi[owner[facei + beginFace]] += bssf[facei];
    }
    return;
}

// * * * * * * * * * * * * * Explicit instantiations  * * * * * * * * * * * //

#define makecpufvcSurfaceIntegrateExecutor(Type)                           \
    template                                                               \
    void cpufvcSurfaceIntegrateExecutor::fvcSurfaceIntegrateInternal<Type> \
    (                                                                      \
        const label nInternalFaces,                                        \
        const deviceField<label>& owner,                                   \
        const deviceField<label>& neighbour,                               \
        const deviceField<Type>& ssfi,                                     \
        deviceField<Type>& vfi                                             \
    ) const;                                                               \
    template                                                               \
    void cpufvcSurfaceIntegrateExecutor::fvcSurfaceIntegrateBoundary<Type> \
    (                                                                      \
        const label beginFace,                                             \
        const label patchSize,                                             \
        const deviceField<label>& owner,                                   \
        const deviceField<Type>& bssf,                                     \
        deviceField<Type>& vfi                                             \
    ) const;

makecpufvcSurfaceIntegrateExecutor(scalar)
makecpufvcSurfaceIntegrateExecutor(vector)
makecpufvcSurfaceIntegrateExecutor(tensor)

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

}  // End namespace devicefvc

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

} // End namespace Foam

// ************************************************************************* //


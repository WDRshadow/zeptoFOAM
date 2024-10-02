/*---------------------------------------------------------------------------*\
-------------------------------------------------------------------------------
    Copyright (C) 2023-2024 CINECA
    Copyright (C) 2011-2016 OpenFOAM Foundation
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
template<class Type>
void cpufvcSurfaceIntegrateExecutor::fvcSurfaceSumIntegral
(
    const label nIntFaces,
    const deviceField<label>& owner,
    const deviceField<label>& neighbour,
    const deviceField<Type>& ssf,
    deviceField<Type>& vf
) const
{
    const label * const ownerPtr = owner.begin();
    const label * const neighbourPtr = neighbour.begin();
    const Type * const ssfPtr = ssf.begin();
    Type * const vfPtr = vf.begin();
    for(label facei = 0; facei < nIntFaces; ++facei)
    {
        vfPtr[ownerPtr[facei]] += ssfPtr[facei];
        vfPtr[neighbourPtr[facei]] += ssfPtr[facei];
    }
    return;
}

template<class Type>
void cpufvcSurfaceIntegrateExecutor::fvcSurfaceSumBoundary
(
    const deviceField<label>& faceCells,
    const deviceField<Type>& pssf,
    deviceField<Type>& vf
) const
{
    const label * const faceCellsPtr = faceCells.begin();
    const Type * const pssfPtr = pssf.begin();
    Type * const vfPtr = vf.begin();
    for(label facei = 0; facei < faceCells.size(); ++facei)
    {
        vfPtr[faceCellsPtr[facei]] += pssfPtr[facei];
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
    ) const;                                                               \
    template                                                               \
    void cpufvcSurfaceIntegrateExecutor::fvcSurfaceSumIntegral             \
    (                                                                      \
        const label nIntFaces,                                             \
        const deviceField<label>& owner,                                   \
        const deviceField<label>& neighbour,                               \
        const deviceField<Type>& ssf,                                      \
        deviceField<Type>& vf                                              \
    ) const;                                                               \
    template                                                               \
    void cpufvcSurfaceIntegrateExecutor::fvcSurfaceSumBoundary             \
    (                                                                      \
        const deviceField<label>& faceCells,                               \
        const deviceField<Type>& pssf,                                     \
        deviceField<Type>& vf                                              \
    ) const;

makecpufvcSurfaceIntegrateExecutor(scalar)
makecpufvcSurfaceIntegrateExecutor(vector)
makecpufvcSurfaceIntegrateExecutor(tensor)

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

}  // End namespace devicefvc

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

} // End namespace Foam

// ************************************************************************* //


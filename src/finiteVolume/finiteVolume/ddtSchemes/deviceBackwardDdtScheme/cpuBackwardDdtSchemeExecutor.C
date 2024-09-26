/*---------------------------------------------------------------------------*\
-------------------------------------------------------------------------------
    Copyright (C) 2023-2024 CINECA
    Copyright (C) 2011-2018 OpenFOAM Foundation
    Copyright (C) 2017,2023 OpenCFD Ltd.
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

#include "cpuBackwardDdtSchemeExecutor.H"
#include "tmp.H"

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

namespace Foam
{

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

namespace fv
{

// * * * * * * * * * * * * Public Member Functions * * * * * * * * * * * * * //

template<class Type>
void cpuBackwardDdtSchemeExecutor::fvmBackInternal
(
    const scalar rDeltaT,
    const scalar coefft,
    const scalar coefft0,
    const scalar coefft00,
    const deviceGeometricField<Type, fvPatchField, volMesh>& vf,
    deviceFvMatrix<Type>& fvm
) const
{
    // missing old time cell volumes if the mesh is moving
    const label nCells = vf.mesh().nCells();

    const deviceField<scalar>& Vsc = vf.mesh().V();
    const deviceField<Type>& vf0  = vf.oldTime().internalField();
    const deviceField<Type>& vf00 = vf.oldTime().oldTime().internalField();
    deviceField<scalar>& diag = fvm.diag(false);
    deviceField<Type>& source = fvm.source();

    for(int celli = 0; celli < nCells; ++celli)
    {
        const double rDeltaTxVsc = rDeltaT*Vsc[celli];
        diag[celli] = coefft*rDeltaTxVsc;
        source[celli] = rDeltaTxVsc*(coefft0*vf0[celli] -
                                    coefft00*vf00[celli]);
    }

    return;
}

// * * * * * * * * * * * * * Explicit instantiations  * * * * * * * * * * * //

#define makeDeviceBackwardDdtSchemeExecutor(Type)                    \
    template void                                                    \
    cpuBackwardDdtSchemeExecutor::fvmBackInternal<Type>              \
    (                                                                \
        const scalar rDeltaT,                                        \
        const scalar coefft,                                         \
        const scalar coefft0,                                        \
        const scalar coefft00,                                       \
        const deviceGeometricField<Type, fvPatchField, volMesh>& vf, \
        deviceFvMatrix<Type>& fvm                                    \
    ) const;

makeDeviceBackwardDdtSchemeExecutor(scalar)
makeDeviceBackwardDdtSchemeExecutor(vector)

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

} // End namespace fv

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

} // End namespace Foam

// ************************************************************************* //


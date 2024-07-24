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

#include "deviceLimitedSurfaceInterpolationScheme.H"

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

namespace Foam
{

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

#define makedeviceBaseLimitedSurfaceInterpolationScheme(Type)                  \
                                                                               \
defineNamedTemplateTypeNameAndDebug                                            \
(                                                                              \
    deviceLimitedSurfaceInterpolationScheme<Type>,                             \
    0                                                                          \
);                                                                             \
                                                                               \
defineTemplateRunTimeSelectionTable                                            \
(                                                                              \
    deviceLimitedSurfaceInterpolationScheme<Type>,                             \
    Mesh                                                                       \
);                                                                             \
                                                                               \
defineTemplateRunTimeSelectionTable                                            \
(                                                                              \
    deviceLimitedSurfaceInterpolationScheme<Type>,                             \
    MeshFlux                                                                   \
);

makedeviceBaseLimitedSurfaceInterpolationScheme(scalar)
makedeviceBaseLimitedSurfaceInterpolationScheme(vector)
// makeBaseLimitedSurfaceInterpolationScheme(sphericalTensor)
// makeBaseLimitedSurfaceInterpolationScheme(symmTensor)
makedeviceBaseLimitedSurfaceInterpolationScheme(tensor)


// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

} // End namespace Foam

// ************************************************************************* //

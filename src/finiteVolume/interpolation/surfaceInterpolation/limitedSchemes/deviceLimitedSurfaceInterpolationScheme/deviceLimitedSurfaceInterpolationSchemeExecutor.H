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
    deviceLimitedSurfaceInterpolationSchemeExecutor

Description
    List of executors used as Visitors in the deviceLimitedSurfaceInterpolationScheme class

SourceFiles
    deviceLimitedSurfaceInterpolationSchemeExecutor.H
*/


#ifndef device_LimitedSurfaceInterpolationScheme_Executor_H
#define device_LimitedSurfaceInterpolationScheme_Executor_H

#ifdef have_cuda
#include "cudaLimitedSurfaceInterpolationSchemeExecutor.H"
#else
#include "cpuLimitedSurfaceInterpolationSchemeExecutor.H"
#endif
#include <variant>

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

namespace Foam
{

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

using deviceLimitedSurfaceInterpolationSchemeExecutor = std::variant
    <
#ifdef have_cuda
    cudaLimitedSurfaceInterpolationSchemeExecutor
#else
    cpuLimitedSurfaceInterpolationSchemeExecutor
#endif
    >;

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

} // End namespace Foam

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

#endif

// ************************************************************************* //


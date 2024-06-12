/*---------------------------------------------------------------------------*-------------------------------------------------------------------------------
    Copyright (C) 2011-2016 OpenFOAM Foundation
    Copyright (C) 2019-2022 OpenCFD Ltd.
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
    deviceNutUSpaldingWallFunctionExecutor

Description
    List of executors used as Visitors in the deviceNutUSpaldingWallFunction class

SourceFiles
    deviceNutUSpaldingWallFunctionExecutor.H
*/


#ifndef device_NutUSpaldingWallFunction_Executor_H
#define device_NutUSpaldingWallFunction_Executor_H

#ifdef have_cuda
#include "cudaNutUSpaldingWallFunctionExecutor.H"
#else
#include "cpuNutUSpaldingWallFunctionExecutor.H"
#endif
#include <variant>

namespace Foam
{

using deviceNutUSpaldingWallFunctionExecutor = std::variant
    <
#ifdef have_cuda
    cudaNutUSpaldingWallFunctionExecutor
#else
    cpuNutUSpaldingWallFunctionExecutor
#endif
    >;

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

} // End namespace Foam

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

#endif

// ************************************************************************* //


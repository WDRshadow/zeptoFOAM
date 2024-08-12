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
    deviceWALEExecutor

Description
    List of fieldExecutors used as Visitors in the deviceWALE class

SourceFiles
    deviceWALEExecutor.H
*/


#ifndef device_WALE_Executor_H
#define device_WALE_Executor_H

#ifdef have_cuda
#include "cudaWALEExecutor.H"
#else
#include "cpuWALEExecutor.H"
#endif
#include <variant>

namespace Foam
{

using deviceWALEExecutor = std::variant
    <
#ifdef have_cuda
    cudaWALEExecutor
#else
    cpuWALEExecutor
#endif
    >;


// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

} // End namespace Foam

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

#endif

// ************************************************************************* //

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
    deviceFieldExecutor

Description
    List of fieldExecutors used as Visitors in the deviceField class

SourceFiles
    deviceFieldExecutor.H
*/


#ifndef device_Field_Executor_H
#define device_Field_Executor_H

#ifdef have_cuda
#include "cudaFieldExecutor.H"
#else
#include "cpuFieldExecutor.H"
#endif
#include <variant>

namespace Foam
{

using deviceFieldExecutor = std::variant
    <
#ifdef have_cuda
    cudaFieldExecutor
#else
    cpuFieldExecutor
#endif
    >;


// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

} // End namespace Foam

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

#endif

// ************************************************************************* //

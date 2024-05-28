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
    devicelduMatrixExecutor

Description
    List of executors used as Visitors in the devicelduMatrix class

SourceFiles
    devicelduMatrixExecutor.H
*/


#ifndef device_lduMatrix_Executor_H
#define device_lduMatrix_Executor_H

#ifdef have_cuda
#include "cudalduMatrixExecutor.H"
#else
#include "cpulduMatrixExecutor.H"
#endif
#include <variant>

namespace Foam
{

using devicelduMatrixExecutor = std::variant
    <
#ifdef have_cuda
    cudalduMatrixExecutor
#else
    cpulduMatrixExecutor
#endif
    >;

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

} // End namespace Foam

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

#endif

// ************************************************************************* //


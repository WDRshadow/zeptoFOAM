/*---------------------------------------------------------------------------*  =========                 |
  \      /  F ield         | OpenFOAM: The Open Source CFD Toolbox
   \    /   O peration     |
    \  /    A nd           | www.openfoam.com
     \/     M anipulation  |
-------------------------------------------------------------------------------
    Copyright (C) 2011-2016 OpenFOAM Foundation
    Copyright (C) 2017-2022 OpenCFD Ltd.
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

Class
    deviceTransformExecutor

Description
    List of executors used as Visitors in the deviceTransform class

SourceFiles
    deviceTransformExecutor.H
*/


#ifndef device_Transform_Executor_H
#define device_Transform_Executor_H

#ifdef have_cuda
#include "cudaTransformExecutor.H"
#else
#include "cpuTransformExecutor.H"
#endif
#include <variant>

namespace Foam
{

using deviceTransformExecutor = std::variant
    <
#ifdef have_cuda
    cudaTransformExecutor
#else
    cpuTransformExecutor
#endif
    >;

/* std::visit([this, &otherArguments](const auto& exec)
               { exec.FunctionName(*this, otherArguments); },
                 exec_); */

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

} // End namespace Foam

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

#endif

// ************************************************************************* //


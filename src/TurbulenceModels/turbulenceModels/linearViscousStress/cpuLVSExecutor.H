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
    cpuWALEExecutor

Description
    cpu visitor of the deviceWALE class

SourceFiles
    cpuWALEExecutor.H
    cpuWALEExecutor.C
*/

#ifndef cpu_LVS_Executor_H
#define cpu_LVS_Executor_H

#include "deviceField.H"

namespace Foam
{

// Forward Declarations

class cpuLVSExecutor
{
public:

    cpuLVSExecutor() {};

    ~cpuLVSExecutor() {};

    void divArgLVS
    (
        const deviceField<scalar>& nuEff,
        const deviceField<tensor>& gradU,
        deviceField<tensor>& divArg
    ) const;
};

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

} // End namespace Foam

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

#endif

// ************************************************************************* //

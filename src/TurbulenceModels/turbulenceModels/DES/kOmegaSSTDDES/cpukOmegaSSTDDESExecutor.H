/*---------------------------------------------------------------------------*-------------------------------------------------------------------------------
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
    cpukOmegaSSTDDESExecutor

Description
    cpu visitor of the devicekOmegaSSTDDES class

SourceFiles
    cpukOmegaSSTDDESExecutor.H
    cpukOmegaSSTDDESExecutor.C
*/

#ifndef cpu_kOmegaSSTDDES_Executor_H
#define cpu_kOmegaSSTDDES_Executor_H

#include "scalar.H"
#include "deviceGeometricField.H"
#include "deviceVolFieldsFwd.H"

namespace Foam
{

class cpukOmegaSSTDDESExecutor
{
public:

    cpukOmegaSSTDDESExecutor() {};

    ~cpukOmegaSSTDDESExecutor() {};

    void fd
    (
        scalar Cd1,
        scalar Cd2,
        const deviceVolScalarField& r,
        deviceVolScalarField& fd
    ) const;
};

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

} // End namespace Foam

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

#endif

// ************************************************************************* //


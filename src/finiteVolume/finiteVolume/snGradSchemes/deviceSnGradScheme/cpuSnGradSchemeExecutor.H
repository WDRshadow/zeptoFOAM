/*---------------------------------------------------------------------------*\
-------------------------------------------------------------------------------
    Copyright (C) 2011 OpenFOAM Foundation
    Copyright (C) 2021 OpenCFD Ltd.
    Copyright (C) 2023-2024 Cineca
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
    cpuSnGradSchemeExecutor

Description
    cpu visitor of the deviceSnGradScheme class

SourceFiles
    cpuSnGradSchemeExecutor.H
    cpuSnGradSchemeExecutor.C
*/

#ifndef cpu_SnGradScheme_Executor_H
#define cpu_SnGradScheme_Executor_H

#include "deviceField.H"

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

namespace Foam
{

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

namespace fv
{

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

// Forward Declarations

class cpuSnGradSchemeExecutor
{
public:

    cpuSnGradSchemeExecutor() {};

    ~cpuSnGradSchemeExecutor() {};

    // Compute snGrad
    template<class Type>
    void snGradInternalFieldExecutor
    (
        const label nInternalFaces,
        const deviceList<label>& owner,
        const deviceList<label>& neighbour,
        const deviceField<scalar>& deltaCoeffs,
        const deviceField<Type>& vfi,
        deviceField<Type>& ssfi
    ) const;

};

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

} // End namespace fv

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

} // End namespace Foam

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

#endif

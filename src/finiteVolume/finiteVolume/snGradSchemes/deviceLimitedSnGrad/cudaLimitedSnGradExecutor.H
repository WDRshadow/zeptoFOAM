/*---------------------------------------------------------------------------*\
-------------------------------------------------------------------------------
    Copyright (C) 2011-2016 OpenFOAM Foundation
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
    cudaLimitedSnGradExecutor

Description
    cuda visitor of the deviceLimitedSnGrad class

SourceFiles
    cudaLimitedSnGradExecutor.H
    cudaLimitedSnGradExecutor.cu
*/

#ifndef cuda_LimitedSnGrad_Executor_H
#define cuda_LimitedSnGrad_Executor_H

#include "deviceGeometricField.H"

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

namespace Foam
{

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

namespace fv
{

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //


class cudaLimitedSnGradExecutor
{
public:

    cudaLimitedSnGradExecutor() {};

    ~cudaLimitedSnGradExecutor() {};

    template<class Type>
    void computeLimiterExecutor
    (
        const scalar limitCoeff,
        const deviceGeometricField<Type, fvsPatchField, surfaceMesh>& vfSnGrad,
        const deviceGeometricField<Type, fvsPatchField, surfaceMesh>& corr,
        deviceSurfaceScalarField& limiter
    ) const;

};

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

} // End namespace fv

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

} // End namespace Foam

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

#endif

// ************************************************************************* //


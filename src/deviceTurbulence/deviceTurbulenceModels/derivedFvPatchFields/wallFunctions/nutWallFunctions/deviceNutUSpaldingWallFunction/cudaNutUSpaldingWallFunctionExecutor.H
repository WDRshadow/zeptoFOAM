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
    cudaNutUSpaldingWallFunctionExecutor

Description
    cuda visitor of the deviceNutUSpaldingWallFunction class

SourceFiles
    cudaNutUSpaldingWallFunctionExecutor.H
    cudaNutUSpaldingWallFunctionExecutor.cu
*/

#ifndef cuda_NutUSpaldingWallFunction_Executor_H
#define cuda_NutUSpaldingWallFunction_Executor_H

#include "deviceField.H"

namespace Foam
{

// Forward Declarations
// class deviceNutUSpaldingWallFunction;

class cudaNutUSpaldingWallFunctionExecutor
{
public:

    cudaNutUSpaldingWallFunctionExecutor() {};

    ~cudaNutUSpaldingWallFunctionExecutor() {};

    void calcNut
    (
        const deviceField<scalar>& UTau,
        const deviceField<scalar>& magGradU,
        const deviceField<scalar>& nuw,
        deviceField<scalar>& nutw
    ) const;

    void calcNutTol
    (
        const scalar tolerance,
        const deviceField<scalar>& err,
        const deviceField<scalar>& patchField,
        deviceField<scalar>& nutw
    ) const;

    void calcUTau
    (
        const scalar tolerance,
        const scalar maxIter,
        const scalar kappa,
        const scalar E,
        const deviceField<scalar>& nutw,
        const deviceField<scalar>& nuw,
        const deviceField<scalar>& magGradU,
        const deviceField<scalar>& magUp,
        const deviceField<scalar>& y,
        deviceField<scalar>& err,
        deviceField<scalar>& uTau
    ) const;

};

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

} // End namespace Foam

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

#endif

// ************************************************************************* //


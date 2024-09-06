/*---------------------------------------------------------------------------*\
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
    cudaOmegaWallFunctionExecutor

Description
    cuda visitor of the deviceOmegaWallFunctionPatchField class

SourceFiles
    cudaOmegaWallFunctionExecutor.H
    cudaOmegaWallFunctionExecutor.C
\*-------------------------------------------------------------------------------*/

#ifndef cuda_omegaWallFunction_Executor_H
#define cuda_omegaWallFunction_Executor_H

#include "deviceField.H"
#include "deviceVolFieldsFwd.H"
#include "deviceGeometricField.H"
// #include "deviceOmegaWallFunctionPatchField.H"
#include "devicePatchField.H"

namespace Foam
{

// Forward Declarations
// class deviceOmegaWallFunctionFvPatchField;

class cudaOmegaWallFunctionExecutor
{
public:

    cudaOmegaWallFunctionExecutor() {};

    ~cudaOmegaWallFunctionExecutor() {};

    void weightsComputation
    (
        const deviceField<label>&  faceCells,
              deviceField<scalar>& wheights
    ) const;

    void applyZeroGradientCond
    (
        const deviceField<label>& faceCells,
        const deviceField<scalar>& omega,
              devicePatchField<scalar>& omegaPatch
    ) const;

    void calculateOmegaStepWise
    (
        const deviceField<label>&  faceCells,
        const deviceField<scalar>& k,
        const deviceField<scalar>& nuw,
        const deviceField<scalar>& cornerWeights,
        const deviceField<scalar>& y,
              deviceField<scalar>& omega0,
        const scalar               Cmu25,
        const scalar               beta1,
        const scalar               kappa,
        const scalar               yPlusLam
    ) const;

    void calculateOmegaBinomial
    (
        const deviceField<label>&  faceCells,
        const deviceField<scalar>& k,
        const deviceField<scalar>& nuw,
        const deviceField<scalar>& cornerWeights,
        const deviceField<scalar>& y,
              deviceField<scalar>& omega0,
        const scalar               Cmu25,
        const scalar               beta1,
        const scalar               kappa,
        const scalar               yPlusLam,
        const scalar               n
    ) const;

    void calculateOmegaMax
    (
        const deviceField<label>&  faceCells,
        const deviceField<scalar>& k,
        const deviceField<scalar>& nuw,
        const deviceField<scalar>& cornerWeights,
        const deviceField<scalar>& y,
              deviceField<scalar>& omega0,
        const scalar               Cmu25,
        const scalar               beta1,
        const scalar               kappa,
        const scalar               yPlusLam
    ) const;
    
    void calculateOmegaExponential
    (
        const deviceField<label>&  faceCells,
        const deviceField<scalar>& k,
        const deviceField<scalar>& nuw,
        const deviceField<scalar>& cornerWeights,
        const deviceField<scalar>& y,
              deviceField<scalar>& omega0,
        const scalar               Cmu25,
        const scalar               beta1,
        const scalar               kappa,
        const scalar               yPlusLam
    ) const;

    void calculateOmegaTanh
    (
        const deviceField<label>&  faceCells,
        const deviceField<scalar>& k,
        const deviceField<scalar>& nuw,
        const deviceField<scalar>& cornerWeights,
        const deviceField<scalar>& y,
              deviceField<scalar>& omega0,
        const scalar               Cmu25,
        const scalar               beta1,
        const scalar               kappa,
        const scalar               yPlusLam
    ) const;

    void calculateG
    (
        const deviceField<label>&  faceCells,
        const deviceField<scalar>& k,
        const deviceField<scalar>& nuw,
        const deviceField<scalar>& nutw,
        const deviceField<scalar>& cornerWeights,
        const deviceField<scalar>& y,
        const deviceField<scalar>& magGradUw,
              deviceField<scalar>& G0,
        const scalar               Cmu25,
        const scalar               beta1,
        const scalar               kappa,
        const scalar               yPlusLam,
        const bool                 blenderNotStepWise
    ) const;

    void computeUpdateCoeffs
    (
        const deviceField<label>& faceCells,
        const deviceField<scalar>& G0,
        const deviceField<scalar>& omega0,
              deviceField<scalar>& G,
              deviceField<scalar>& omega
    ) const;

    void computeWeigthedUpdateCoeffs
    (
        const scalar              tol,
        const deviceField<label>& faceCells,
        const deviceField<scalar>& G0,
        const deviceField<scalar>& omega0,
        const deviceField<scalar>& weights,
              deviceField<scalar>& G,
              deviceField<scalar>& omega,
              deviceField<scalar>& omegaf
    ) const;

};

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

} // End namespace Foam

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

#endif

// ************************************************************************* //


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
    cudaBackwardDdtSchemeExecutor

Description
    cuda visitor of the deviceBackwardDdtScheme class

SourceFiles
    cudaBackwardDdtSchemeExecutor.H
    cudaBackwardDdtSchemeExecutor.cu
*/

#ifndef cuda_BackwardDdtScheme_Executor_H
#define cuda_BackwardDdtScheme_Executor_H

#include "deviceGeometricField.H"
#include "deviceFvMatrix.H"

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

namespace Foam
{

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

namespace fv
{

// Forward Declarations

class cudaBackwardDdtSchemeExecutor
{
public:

    cudaBackwardDdtSchemeExecutor() {};

    ~cudaBackwardDdtSchemeExecutor() {};

    template<class Type>
    void fvmBackInternal
    (
        const scalar rDeltaT,
        const scalar coefft,
        const scalar coefft0,
        const scalar coefft00,
        const deviceGeometricField<Type, fvPatchField, volMesh>& vf,
        deviceFvMatrix<Type>& fvm
    ) const;

};

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

} // End namespace fv

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

} // End namespace Foam

#endif

// ************************************************************************* //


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
    cudaGaussLaplacianSchemeExecutor

Description
    cuda visitor of the deviceGaussLaplacianScheme class

SourceFiles
    cudaGaussLaplacianSchemeExecutor.H
    cudaGaussLaplacianSchemeExecutor.cu
*/

#ifndef cuda_GaussLaplacianScheme_Executor_H
#define cuda_GaussLaplacianScheme_Executor_H

#include "deviceField.H"

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

namespace Foam
{

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

namespace fv
{

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

// Forward Declarations

class cudaGaussLaplacianSchemeExecutor
{
public:

    cudaGaussLaplacianSchemeExecutor() {};

    ~cudaGaussLaplacianSchemeExecutor() {};

    void fvmLaplacianUncorrectedInternal
    (
        const label nFaces,
        const deviceField<label>& owner,
        const deviceField<label>& neighbour,
        const deviceField<scalar>& gammaMagSfi,
        const deviceField<scalar>& deltaCoeffsi,
        deviceField<scalar>& diag,
        deviceField<scalar>& upper
    ) const;

    template<class Type>
    void fvmLaplacianUncorrectedBoundary
    (
        const label patchSize,
        const deviceField<scalar>& gammaMagSfbf,
        const deviceField<Type>& gradientInternalCoeffs,
        const deviceField<Type>& gradientBoundaryCoeffs,
        deviceField<Type>& internalCoeffs,
        deviceField<Type>& boundaryCoeffs
    ) const;

};

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

} // End namespace fv

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

} // End namespace Foam

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

#endif

// ************************************************************************* //


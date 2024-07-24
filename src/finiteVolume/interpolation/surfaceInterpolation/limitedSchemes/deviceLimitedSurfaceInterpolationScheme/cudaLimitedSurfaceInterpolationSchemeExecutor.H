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
    cudaLimitedSurfaceInterpolationSchemeExecutor

Description
    cuda visitor of the deviceLimitedSurfaceInterpolationScheme class

SourceFiles
    cudaLimitedSurfaceInterpolationSchemeExecutor.H
    cudaLimitedSurfaceInterpolationSchemeExecutor.cu
*/

#ifndef cuda_LimitedSurfaceInterpolationScheme_Executor_H
#define cuda_LimitedSurfaceInterpolationScheme_Executor_H

#include "deviceField.H"

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

namespace Foam
{

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

// Forward Declarations

class cudaLimitedSurfaceInterpolationSchemeExecutor
{
public:

    cudaLimitedSurfaceInterpolationSchemeExecutor() {};

    ~cudaLimitedSurfaceInterpolationSchemeExecutor() {};

    void weights
    (
        const deviceField<scalar>& CDweights,
        const deviceField<scalar>& faceFlux,
        deviceField<scalar>& pWeights
    ) const;
};

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

} // End namespace Foam

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

#endif

// ************************************************************************* //


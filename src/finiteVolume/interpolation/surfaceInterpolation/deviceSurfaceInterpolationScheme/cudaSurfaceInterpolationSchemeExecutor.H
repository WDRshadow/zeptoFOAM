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
    cudaSurfaceInterpolationSchemeExecutor

Description
    cuda visitor of the deviceSurfaceInterpolationScheme class

SourceFiles
    cudaSurfaceInterpolationSchemeExecutor.H
    cudaSurfaceInterpolationSchemeExecutor.cu
*/

#ifndef cuda_SurfaceInterpolationScheme_Executor_H
#define cuda_SurfaceInterpolationScheme_Executor_H

#include "deviceField.H"

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

namespace Foam
{

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

// Forward Declarations

class cudaSurfaceInterpolationSchemeExecutor
{
public:

    cudaSurfaceInterpolationSchemeExecutor() {};

    ~cudaSurfaceInterpolationSchemeExecutor() {};

    template<class Type>
    void interpolateInternal
    (
        const label nFaces,
        const deviceField<label>& owner,
        const deviceField<label>& neighbour,
        const deviceField<Type>& vfi,
        const deviceField<scalar>& lambda,
        deviceField<Type>& sfi
    ) const;

    template<class Type>
    void interpolateBoundary
    (
        const label patchSize,
        const deviceField<Type>& pvf,
        deviceField<Type>& psf
    ) const;


    template<class Type>
    void interpolateCoupledBoundary
    (
        const label patchSize,
        const deviceField<Type>& pvfInt,
        const deviceField<Type>& pvfNei,
        const deviceField<scalar>& pLambda,
        deviceField<Type>& psf
    ) const;

    template<class Type>
    void dotInterpolateInternal
    (
        const label nFaces,
        const deviceField<label>& owner,
        const deviceField<label>& neighbour,
        const deviceField<vector>& Sfi,
        const deviceField<Type>& vfi,
        const deviceField<scalar>& lambda,
        deviceField<typename innerProduct<vector, Type>::type>& sfi
    ) const;

    template<class Type>
    void dotInterpolateBoundary
    (
        const label patchSize,
        const deviceField<vector>& pSf,
        const deviceField<Type>& pvf,
        deviceField<typename innerProduct<vector, Type>::type>& psf
    ) const;

    template<class Type>
    void dotInterpolateCoupledBoundary
    (
        const label patchSize,
        const deviceField<vector>& pSf,
        const deviceField<Type>& pvfInt,
        const deviceField<Type>& pvfNei,
        const deviceField<scalar>& pLambda,
        deviceField<typename innerProduct<vector, Type>::type>& psf
    ) const;

};

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

} // End namespace Foam

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

#endif

// ************************************************************************* //


/*---------------------------------------------------------------------------*\
  =========                 |
  \\      /  F ield         | OpenFOAM: The Open Source CFD Toolbox
   \\    /   O peration     |
    \\  /    A nd           | www.openfoam.com
     \\/     M anipulation  |
-------------------------------------------------------------------------------
    Copyright (C) 2011-2016 OpenFOAM Foundation
    Copyright (C) 2017-2022 OpenCFD Ltd.
    Copyright (C) 2022-2023 Cineca
-------------------------------------------------------------------------------
License
    This file is part of OpenFOAM.

    OpenFOAM is free software: you can redistribute it and/or modify it
    under the terms of the GNU General Public License as published by
    the Free Software Foundation, either version 3 of the License, or
    (at your option) any later version.

    OpenFOAM is distributed in the hope that it will be useful, but WITHOUT
    ANY WARRANTY; without even the implied warranty of MERCHANTABILITY or
    FITNESS FOR A PARTICULAR PURPOSE.  See the GNU General Public License
    for more details.

    You should have received a copy of the GNU General Public License
    along with OpenFOAM.  If not, see <http://www.gnu.org/licenses/>.

\*---------------------------------------------------------------------------*/

#include "cpuSurfaceInterpolationSchemeExecutor.H"

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

namespace Foam
{

// * * * * * * * * * * * *  Public Member Functions * * * * * * * * * * * *  //

template<class Type>
void cpuSurfaceInterpolationSchemeExecutor::interpolateInternal
(
    const label nFaces,
    const deviceField<label>& owner,
    const deviceField<label>& neighbour,
    const deviceField<Type>& vfi,
    const deviceField<scalar>& lambda,
    deviceField<Type>& sfi
) const
{
    for (int facei = 0; facei < nFaces; ++facei)
    {
        sfi[facei] = lambda[facei]*(vfi[owner[facei]] - vfi[neighbour[facei]])
                    + vfi[neighbour[facei]];
    }
    return;
}

template<class Type>
void cpuSurfaceInterpolationSchemeExecutor::interpolateBoundary
(
    const label patchSize,
    const deviceField<Type>& pvf,
    deviceField<Type>& psf
) const
{
    for (int facei = 0; facei < patchSize; ++facei)
    {
        psf[facei] = pvf[facei];
    }
    return;
}

template<class Type>
void cpuSurfaceInterpolationSchemeExecutor::interpolateCoupledBoundary
(
    const label patchSize,
    const deviceField<Type>& pvfInt,
    const deviceField<Type>& pvfNei,
    const deviceField<scalar>& pLambda,
    deviceField<Type>& psf
) const
{
    for (int facei = 0; facei < patchSize; ++facei)
    {
        psf[facei] = pLambda[facei]*(pvfInt[facei] - pvfNei[facei])
                    + pvfNei[facei];
    }
    return;
}

template<class Type>
void cpuSurfaceInterpolationSchemeExecutor::dotInterpolateInternal
(
    const label nFaces,
    const deviceField<label>& owner,
    const deviceField<label>& neighbour,
    const deviceField<vector>& Sfi,
    const deviceField<Type>& vfi,
    const deviceField<scalar>& lambda,
    deviceField<typename innerProduct<vector, Type>::type>& sfi
) const
{
    for (int facei = 0; facei < nFaces; ++facei)
    {
        sfi[facei] = Sfi[facei] &
                    (
                        lambda[facei]*(vfi[owner[facei]] - vfi[neighbour[facei]]) +
                        vfi[neighbour[facei]]
                    );
    }
    return;
}

template<class Type>
void cpuSurfaceInterpolationSchemeExecutor::dotInterpolateBoundary
(
    const label patchSize,
    const deviceField<vector>& pSf,
    const deviceField<Type>& pvf,
    deviceField<typename innerProduct<vector, Type>::type>& psf
) const
{
    for (int facei = 0; facei < patchSize; ++facei)
    {
        psf[facei] = pSf[facei] & pvf[facei];
    }
    return;
}

template<class Type>
void cpuSurfaceInterpolationSchemeExecutor::dotInterpolateCoupledBoundary
(
    const label patchSize,
    const deviceField<vector>& pSf,
    const deviceField<Type>& pvfInt,
    const deviceField<Type>& pvfNei,
    const deviceField<scalar>& pLambda,
    deviceField<typename innerProduct<vector, Type>::type>& psf
) const
{
    for (int facei = 0; facei < patchSize; ++facei)
    {
        psf[facei] = pSf[facei] &
                    (
                        pLambda[facei]*(pvfInt[facei] - pvfNei[facei]) +
                        pvfNei[facei]
                    );
    }
    return;
}

// * * * * * * * * * * * * * Explicit instantiations  * * * * * * * * * * * //

#define makecpuSurfaceInterpolationSchemeExecutorInterpolate(Type)              \
template                                                                        \
void cpuSurfaceInterpolationSchemeExecutor::interpolateInternal<Type>           \
(                                                                               \
    const label nFaces,                                                         \
    const deviceField<label>& owner,                                            \
    const deviceField<label>& neighbour,                                        \
    const deviceField<Type>& vfi,                                               \
    const deviceField<scalar>& lambda,                                          \
    deviceField<Type>& sfi                                                      \
) const;                                                                        \
template                                                                        \
void cpuSurfaceInterpolationSchemeExecutor::interpolateBoundary<Type>           \
(                                                                               \
    const label patchSize,                                                      \
    const deviceField<Type>& pvf,                                               \
    deviceField<Type>& psf                                                      \
) const;                                                                        \
template                                                                        \
void cpuSurfaceInterpolationSchemeExecutor::interpolateCoupledBoundary<Type>    \
(                                                                               \
    const label patchSize,                                                      \
    const deviceField<Type>& pvfInt,                                            \
    const deviceField<Type>& pvfNei,                                            \
    const deviceField<scalar>& pLambda,                                         \
    deviceField<Type>& psf                                                      \
) const;

#define makecpuSurfaceInterpolationSchemeExecutorDotInterpolate(Type)           \
template                                                                        \
void cpuSurfaceInterpolationSchemeExecutor::dotInterpolateInternal<Type>        \
(                                                                               \
    const label nFaces,                                                         \
    const deviceField<label>& owner,                                            \
    const deviceField<label>& neighbour,                                        \
    const deviceField<vector>& Sfi,                                             \
    const deviceField<Type>& vfi,                                               \
    const deviceField<scalar>& pLambda,                                         \
    deviceField<typename innerProduct<vector, Type>::type>& sfi                 \
) const;                                                                        \
template                                                                        \
void cpuSurfaceInterpolationSchemeExecutor::dotInterpolateBoundary<Type>        \
(                                                                               \
    const label patchSize,                                                      \
    const deviceField<vector>& pSf,                                             \
    const deviceField<Type>& pvf,                                               \
    deviceField<typename innerProduct<vector, Type>::type>& psf                 \
) const;                                                                        \
template                                                                        \
void cpuSurfaceInterpolationSchemeExecutor::dotInterpolateCoupledBoundary<Type> \
(                                                                               \
    const label patchSize,                                                      \
    const deviceField<vector>& pSf,                                             \
    const deviceField<Type>& pvfInt,                                            \
    const deviceField<Type>& pvfNei,                                            \
    const deviceField<scalar>& pLambda,                                         \
    deviceField<typename innerProduct<vector, Type>::type>& psf                 \
) const;

makecpuSurfaceInterpolationSchemeExecutorInterpolate(scalar)
makecpuSurfaceInterpolationSchemeExecutorInterpolate(vector)
makecpuSurfaceInterpolationSchemeExecutorInterpolate(tensor)

makecpuSurfaceInterpolationSchemeExecutorDotInterpolate(vector)
makecpuSurfaceInterpolationSchemeExecutorDotInterpolate(tensor)

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

} // End namespace Foam

// ************************************************************************* //


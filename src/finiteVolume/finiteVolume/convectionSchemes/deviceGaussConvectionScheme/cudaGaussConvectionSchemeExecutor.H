/*---------------------------------------------------------------------------*  =========                 |
  \      /  F ield         | OpenFOAM: The Open Source CFD Toolbox
   \    /   O peration     |
    \  /    A nd           | www.openfoam.com
     \/     M anipulation  |
-------------------------------------------------------------------------------
    Copyright (C) 2011-2017 OpenFOAM Foundation
    Copyright (C) 2016-2022 OpenCFD Ltd.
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


Class
    cudaGaussConvectionSchemeExecutor

Description
    cuda visitor of the deviceGaussConvectionScheme class

SourceFiles
    cudaGaussConvectionSchemeExecutor.H
    cudaGaussConvectionSchemeExecutor.cu
*/

#ifndef cuda_GaussConvectionScheme_Executor_H
#define cuda_GaussConvectionScheme_Executor_H

#include "deviceField.H"

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

namespace Foam
{

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

namespace fv
{

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

// Forward Declarations

class cudaGaussConvectionSchemeExecutor
{
public:

    cudaGaussConvectionSchemeExecutor() {};

    ~cudaGaussConvectionSchemeExecutor() {};

    void fvmGaussDivInternal
    (
        const label nIntFaces,
        const deviceField<label>& owner,
        const deviceField<label>& neighbour,
        const deviceField<scalar>& iweights,
        const deviceField<scalar>& ifaceFlux,
        deviceField<scalar>& diag,
        deviceField<scalar>& upper,
        deviceField<scalar>& lower
    ) const;

    template<class Type>
    void fvmGaussDivBoundary
    (
        const label nPatchFaces,
        const deviceField<label>& owner,
        const deviceField<scalar>& bfaceFlux,
        const deviceField<Type>& valueInternalCoeffs,
        const deviceField<Type>& valueBoundaryCoeffs,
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


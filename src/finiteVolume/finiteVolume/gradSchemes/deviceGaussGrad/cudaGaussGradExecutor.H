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
    cudaGaussGradExecutor

Description
    cuda visitor of the deviceGaussGrad class

SourceFiles
    cudaGaussGradExecutor.H
    cudaGaussGradExecutor.cu
*/

#ifndef cuda_GaussGrad_Executor_H
#define cuda_GaussGrad_Executor_H

#include "deviceField.H"
#include "typeInfo.H"

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

namespace Foam
{

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

namespace fv
{

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

// Forward Declarations

class cudaGaussGradExecutor
{
public:

    cudaGaussGradExecutor() {};

    ~cudaGaussGradExecutor() {};

    template<class Type>
    void computeGaussGradInternal
    (
        const label nFaces,
        const deviceField<label>& owner,
        const deviceField<label>& neighbour,
        const deviceField<vector>& Sf,
        const deviceField<Type>& issf,
        deviceField<typename outerProduct<vector, Type>::type>& igGrad
    ) const;

    template<class Type>
    void computeGaussGradBoundary
    (
        const label beginFace,
        const label patchSize,
        const deviceField<label>& owner,
        const deviceField<vector>& pSf,
        const deviceField<Type>& pssf,
        deviceField<typename outerProduct<vector, Type>::type>& igGrad
    ) const;

    template<class Type>
    void correctGaussGradBoundary
    (
        const label patchSize,
        const deviceField<vector>& Sf,
        const deviceField<scalar>& magSf,
        const deviceField<Type>& snGrad,
        deviceField<typename outerProduct<vector, Type>::type>& pgGradbf
    ) const;

};

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

} // End namespace fv

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

} // End namespace Foam

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

#endif

// ************************************************************************* //


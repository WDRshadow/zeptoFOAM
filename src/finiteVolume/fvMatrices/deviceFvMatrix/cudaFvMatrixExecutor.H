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
    cudaFvMatrixExecutor

Description
    cuda visitor of the deviceFvMatrix class

SourceFiles
    cudaFvMatrixExecutor.H
    cudaFvMatrixExecutor.cu
*/

#ifndef cuda_FvMatrix_Executor_H
#define cuda_FvMatrix_Executor_H

#include "deviceField.H"

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

namespace Foam
{

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

// Forward Declarations

class cudaFvMatrixExecutor
{
public:

    cudaFvMatrixExecutor() {};

    ~cudaFvMatrixExecutor() {};

    template<class Type>
    void setReference
    (
        const label celli,
        const Type& value,
        deviceField<Type>& source,
        deviceField<scalar>& diag
    ) const;

    void addBoundaryDiagToInternalField
    (
        const label beginFace,
        const label size,
        const deviceField<label>& owner,
        const deviceField<scalar>& internalCoeffs,
        deviceField<scalar>& diag
    ) const;

    template<class Type>
    void addCmptAvBoundaryDiagToInternalField
    (
        const label beginFace,
        const label size,
        const deviceField<label>& owner,
        const deviceField<Type>& internalCoeffs,
        deviceField<scalar>& diag
    ) const;

    template<class Type>
    void addToSource
    (
        const label beginFace,
        const label size,
        const deviceField<label>& owner,
        const deviceField<Type>& pbc,
        deviceField<Type>& source
    ) const;

    template<class Type>
    void coupledAddToSource
    (
        const label beginFace,
        const label size,
        const deviceField<label>& owner,
        const deviceField<Type>& pbc,
        const deviceField<Type>& pnf,
        deviceField<Type>& source
    ) const;

};

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

} // End namespace Foam

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

#endif

// ************************************************************************* //


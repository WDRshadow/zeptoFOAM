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
    cudaFixedMeanPatchFieldExecutor

Description
    cuda visitor of the deviceFixedMeanPatchField class

SourceFiles
    cudaFixedMeanPatchFieldExecutor.H
    cudaFixedMeanPatchFieldExecutor.cu
*/

#ifndef cuda_FixedMeanPatchField_Executor_H
#define cuda_FixedMeanPatchField_Executor_H

#include "deviceField.H"

namespace Foam
{

// Forward Declarations

class cudaFixedMeanPatchFieldExecutor
{
public:

    cudaFixedMeanPatchFieldExecutor() {};

    ~cudaFixedMeanPatchFieldExecutor() {};

    template <typename T>
    void fixedMeanCalculation
    (
        const int sizeNV,
        const deviceField<scalar>& magSf,
        const deviceField<T>& newValues,
        deviceField<scalar>& meanValuePsiNum,
        deviceField<scalar>& meanValuePsiDen
    ) const;

    template <typename T>
    void NVUpdate
    (
        const int sizeNV,
        const deviceField<scalar>& meanValueDevice,
        const deviceField<scalar>& meanValuePsi,
        deviceField<T>& newValues
    ) const;

};

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

} // End namespace Foam

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

#endif

// ************************************************************************* //


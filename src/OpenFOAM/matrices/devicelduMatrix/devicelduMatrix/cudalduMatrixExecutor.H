/*---------------------------------------------------------------------------*\
  =========                 |
  \\      /  F ield         | OpenFOAM: The Open Source CFD Toolbox
   \\    /   O peration     |
    \\  /    A nd           | www.openfoam.com
     \\/     M anipulation  |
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
    cudalduMatrixExecutor

Description
    cuda visitor of the devicelduMatrix class

SourceFiles
    cudalduMatrixExecutor.H
    cudalduMatrixExecutor.cu
*/

#ifndef cuda_lduMatrix_Executor_H
#define cuda_lduMatrix_Executor_H

#include "deviceField.H"

namespace Foam
{

// Forward Declarations
class devicelduMatrix;

class cudalduMatrixExecutor
{
public:

    cudalduMatrixExecutor() {};

    ~cudalduMatrixExecutor() {};

    void computeSumADiag
    (
        const devicelduMatrix& matrix,
        deviceField<scalar>& sumA
    ) const;

    void computeSumAOffDiag
    (
        const devicelduMatrix& matrix,
        deviceField<scalar>& sumA
    ) const;

    void computeSumAInterfaces
    (
        const devicelduMatrix& matrix,
        const label patchi,
        const deviceField<scalar>& pCoeffs,
        deviceField<scalar>& sumA
    ) const;

    void computeAmulDiag
    (
        const devicelduMatrix& matrix,
        const deviceField<scalar>& psi,
        deviceField<scalar>& Apsi
    ) const;

    void computeAmulOffDiag
    (
        const devicelduMatrix& matrix,
        const deviceField<scalar>& psi,
        deviceField<scalar>& Apsi
    ) const;

    void computeTmulOffDiag
    (
        const devicelduMatrix& matrix,
        const deviceField<scalar>& psi,
        deviceField<scalar>& Apsi
    ) const;

    void computeNormFactor
    (
        const label size,
        const deviceField<scalar>& Apsi,
        const deviceField<scalar>& tmpField,
        const deviceField<scalar>& source,
        deviceField<scalar>& temp
    ) const;

    template<class Type>
    void computeH
    (
        const devicelduMatrix& matrix,
        const deviceField<Type>& psi,
        deviceField<Type>& Hpsi
    ) const;

    template<class Type>
    void computeFaceH
    (
        const devicelduMatrix& matrix,
        const deviceField<Type>& psi,
        deviceField<Type>& faceHpsi
    ) const;

};

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

} // End namespace Foam

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

#endif

// ************************************************************************* //


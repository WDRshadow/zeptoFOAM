/*---------------------------------------------------------------------------*\
-------------------------------------------------------------------------------
    Copyright (C) 2023-2024 CINECA
    Copyright (C) 2011 OpenFOAM Foundation
    Copyright (C) 2019 OpenCFD Ltd.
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
    cudaDiagonalPreconditionerExecutor

Description
    cuda visitor of the deviceDiagonalPreconditioner class

SourceFiles
    cudaDiagonalPreconditionerExecutor.H
    cudaDiagonalPreconditionerExecutor.cu
*/

#ifndef cuda_DiagonalPreconditioner_Executor_H
#define cuda_DiagonalPreconditioner_Executor_H

#include "deviceField.H"

namespace Foam
{

// Forward Declarations

class cudaDiagonalPreconditionerExecutor
{
public:

    cudaDiagonalPreconditionerExecutor() {};

    ~cudaDiagonalPreconditionerExecutor() {};

    void initializePreconditioner
    (
        const deviceField<scalar>& D,
        deviceField<scalar>& rD
    ) const;

    void applyPreconditioner
    (
        const deviceField<scalar>& rA,
        const deviceField<scalar>& rD,
        deviceField<scalar>& wA
    ) const;

};

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

} // End namespace Foam

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

#endif

// ************************************************************************* //


/*---------------------------------------------------------------------------*-------------------------------------------------------------------------------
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
    cudaaDILUPreconditionerExecutor

Description
    cuda visitor of the deviceaDILUPreconditioner class

SourceFiles
    cudaaDILUPreconditionerExecutor.H
    cudaaDILUPreconditionerExecutor.cu
*/

#include "deviceField.H"

#ifndef cuda_aDILUPreconditioner_Executor_H
#define cuda_aDILUPreconditioner_Executor_H

namespace Foam
{


class cudaaDILUPreconditionerExecutor
{
public:

    cudaaDILUPreconditionerExecutor() {};

    ~cudaaDILUPreconditionerExecutor() {};

    void calcReciprocalDExecutor
    (
        const deviceList<label>& upperAddr,
        const deviceList<label>& lowerAddr,
        const deviceField<scalar>& upper,
        const deviceField<scalar>& lower,
        const deviceField<scalar>& rD,
        deviceField<scalar>& rDTmp
    ) const;

    void aDILUPreconditionExecutor
    (
        const deviceList<label>& selfAddr,
        const deviceList<label>& leftAddr,
        const deviceField<scalar>& mat,
        const deviceField<scalar>& w,
        const deviceField<scalar>& rD,
        deviceField<scalar>& wTmp
    ) const;

    void aDILUPreconditionOrderedExecutor
    (
        const deviceList<label>& selfAddr,
        const deviceList<label>& leftAddr,
        const deviceList<label>& faceAddr,
        const deviceField<scalar>& mat,
        const deviceField<scalar>& w,
        const deviceField<scalar>& rD,
        deviceField<scalar>& wTmp
    ) const;

};

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

} // End namespace Foam

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

#endif

// ************************************************************************* //


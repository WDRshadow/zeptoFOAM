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
    cudaLinearUpwindExecutor

Description
    cuda visitor of the deviceLinearUpwindScheme class

SourceFiles
    cudaLinearUpwindExecutor.H
    cudaLinearUpwindExecutor.cu
*/

#ifndef cuda_LinearUpwind_Executor_H
#define cuda_LinearUpwind_Executor_H

#include "deviceField.H"

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

namespace Foam
{

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

// Forward Declarations

class cudaLinearUpwindExecutor
{
public:

    cudaLinearUpwindExecutor() {};

    ~cudaLinearUpwindExecutor() {};

    void computeSfCorrInternal
    (
        const deviceField<label>& owner,
        const deviceField<label>& neighbour,
        const deviceField<vector>& C,
        const deviceField<vector>& Cf,
        const deviceField<scalar>& faceFlux,
        const deviceField<tensor>& gradVf,
        deviceField<vector>& sfCorr
    ) const;

    void computeSfCorrBoundary
    (
        const label beginFace,
        const deviceField<label>& owner,
        const deviceField<vector>& iC,
        const deviceField<vector>& pCf,
        const deviceField<vector>& pd,
        const deviceField<scalar>& pfaceFlux,
        const deviceField<tensor>& igradVf,
        const deviceField<tensor>& pgradVf,
        const deviceField<tensor>& pgradVfNei,
        deviceField<vector>& psfCorr
    ) const;
};

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

} // End namespace Foam

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

#endif

// ************************************************************************* //


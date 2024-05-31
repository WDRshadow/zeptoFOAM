/*---------------------------------------------------------------------------*-------------------------------------------------------------------------------
    Copyright (C) 2023-2024 CINECA
    Copyright (C) 2011-2016 OpenFOAM Foundation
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
    cudaPBiCGExecutor

Description
    cuda visitor of the devicePBiCG class

SourceFiles
    cudaPBiCGExecutor.H
    cudaPBiCGExecutor.cu
*/

#ifndef cuda_PBiCG_Executor_H
#define cuda_PBiCG_Executor_H

#include "label.H"
#include "scalar.H"
#include "vector.H"
#include "tensor.H"

namespace Foam
{

// Forward Declarations
class cudaPBiCGExecutor
{
public:

    cudaPBiCGExecutor() {};

    ~cudaPBiCGExecutor() {};

    void aypxLoop
    (
        const label nCells,
        const scalar beta,
        const scalar * const wAPtr,
        const scalar * const wTPtr,
        scalar * const pAPtr,
        scalar * const pTPtr
    ) const;

    void axpyLoop
    (
        const label nCells,
        const scalar alpha,
        const scalar * const pAPtr,
        const scalar * const wAPtr,
        const scalar * const wTPtr,
        scalar * const psiPtr,
        scalar * const rAPtr,
        scalar * const rTPtr
    ) const;

};

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

} // End namespace Foam

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

#endif

// ************************************************************************* //


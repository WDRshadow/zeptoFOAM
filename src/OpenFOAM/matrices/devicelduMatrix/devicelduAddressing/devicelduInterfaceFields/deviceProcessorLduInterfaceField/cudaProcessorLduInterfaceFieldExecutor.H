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
    cudaProcessorLduInterfaceFieldExecutor

Description
    cuda visitor of the deviceProcessorLduInterfaceField class

SourceFiles
    cudaProcessorLduInterfaceFieldExecutor.H
    cudaProcessorLduInterfaceFieldExecutor.cu
*/

#ifndef cuda_ProcessorLduInterfaceField_Executor_H
#define cuda_ProcessorLduInterfaceField_Executor_H

#include "deviceField.H"

namespace Foam
{

// Forward Declarations
class deviceProcessorLduInterfaceField;

class cudaProcessorLduInterfaceFieldExecutor
{
public:

    cudaProcessorLduInterfaceFieldExecutor() {};

    ~cudaProcessorLduInterfaceFieldExecutor() {};

    void transformCoupleField
    (
        const int sizeF,
        const int cCmpt,
        const int rank,
        const deviceField<tensor>& forwardT,
        deviceField<Foam::scalar>& f
    ) const;

};

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

} // End namespace Foam

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

#endif

// ************************************************************************* //


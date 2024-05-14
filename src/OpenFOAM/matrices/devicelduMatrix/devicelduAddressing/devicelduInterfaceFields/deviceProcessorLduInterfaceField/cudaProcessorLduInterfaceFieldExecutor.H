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


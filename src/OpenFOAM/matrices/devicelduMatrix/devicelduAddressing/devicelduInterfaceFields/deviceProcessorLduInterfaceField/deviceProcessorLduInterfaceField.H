/*---------------------------------------------------------------------------*\
  =========                 |
  \\      /  F ield         | OpenFOAM: The Open Source CFD Toolbox
   \\    /   O peration     |
    \\  /    A nd           | www.openfoam.com
     \\/     M anipulation  |
-------------------------------------------------------------------------------
    Copyright (C) 2011-2016 OpenFOAM Foundation
    Copyright (C) 2017-2022 OpenCFD Ltd.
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
    class deviceProcessorLduInterfaceField

Description
    Abstract base class for processor coupled interfaces.

SourceFiles
    cpuProcessorLduIntefaceField.C
    cudaProcessorLduIntefaceField.cu

*/

#include "deviceField.H"
#include "deviceProcessorLduInterfaceFieldExecutor.H"

#ifndef device_Processor_Ldu_Interface_Field_H
#define device_Processor_Ldu_Interface_Field_H

namespace Foam
{

/*---------------------------------------------------------------------------*\
              Class deviceProcessorLduInterfaceField Declaration
\*---------------------------------------------------------------------------*/

class deviceProcessorLduInterfaceField
{

    // Executor associated with deviceProcessorLduInterfaceField. (CPU, GPU, openMP, etc.)
    static deviceProcessorLduInterfaceFieldExecutor exec_;

public:
    // Constructors

        //- Construct
        deviceProcessorLduInterfaceField() = default;

    // Default destructor for the class
    virtual ~deviceProcessorLduInterfaceField() = default;

    // Member Functions

        // Access

            //- Return communicator used for comms
            virtual label comm() const = 0;

            //- Return processor number
            virtual int myProcNo() const = 0;

            //- Return neighbour processor number
            virtual int neighbProcNo() const = 0;

            //- Is the transform required
            virtual bool doTransform() const = 0;

            //- Return face transformation tensor
            virtual const deviceField<tensor>& forwardT() const = 0;

            //- Return rank of component for transform
            virtual int rank() const = 0;


        //- Transform given patch component field
        void transformCoupleField
        (
            deviceField<scalar>& f,
            const direction cmpt
        ) const;
};

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

} // End namespace Foam

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

#endif

// ************************************************************************* //

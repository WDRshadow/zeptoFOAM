/*---------------------------------------------------------------------------*\
-------------------------------------------------------------------------------
    Copyright (C) 2023-2024 CINECA
    Copyright (C) 2011-2016 OpenFOAM Foundation
    Copyright (C) 2019-2022 OpenCFD Ltd.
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
    class deviceLduInterfaceField

Description
    An abstract base class for implicitly-coupled interface fields
    e.g. processor and cyclic patch fields.

SourceFiles
    deviceLduIntefaceField.C

*/

#include "Pstream.H"
#include "devicelduMatrix.H"
#include "devicelduInterfaceField.H"
#include "deviceField.H"

#ifndef device_Ldu_Interface_Field_H
#define device_Ldu_Interface_Field_H

namespace Foam
{

// Forward Declarations
class deviceLduMatrix;
class devicelduInterfaceField;


/*---------------------------------------------------------------------------*\
              Class deviceLduInterfaceField Declaration
\*---------------------------------------------------------------------------*/

template <typename T>
class deviceLduInterfaceField
:
    public devicelduInterfaceField
{

private:
    // Private member functions
        //- No copy construct
        deviceLduInterfaceField(const deviceLduInterfaceField&) = delete;

        //- No copy assignment
        void operator=(const deviceLduInterfaceField&) = delete;

public:
    // Constructors

        //- Construct given coupled patch
        deviceLduInterfaceField();

    // Default destructor for the class
    virtual ~deviceLduInterfaceField() = default;

    // Member Functions

        // Coupled interface functionality

            //- Initialise neighbour matrix update
            virtual void initInterfaceMatrixUpdate
            (
                deviceField<T>&,
                const bool add,
                //const lduAddressing&,
                const label interfacei,
                const deviceField<T>&,
                const deviceField<scalar>&,
                const Pstream::commsTypes commsType
            ) const
            {}

            //- Update result field based on interface functionality
            virtual void updateInterfaceMatrix
            (
                deviceField<T>&,
                const bool add,
                //const lduAddressing&,
                const label interfacei,
                const deviceField<T>&,
                const deviceField<scalar>&,
                const Pstream::commsTypes commsType
            ) const = 0;
};

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

} // End namespace Foam

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

#endif

// ************************************************************************* //

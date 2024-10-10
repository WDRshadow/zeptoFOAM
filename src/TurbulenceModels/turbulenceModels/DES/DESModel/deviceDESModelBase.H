/*---------------------------------------------------------------------------*\
-------------------------------------------------------------------------------
    Copyright (C) 2015 OpenFOAM Foundation
    Copyright (C) 2019-2022 OpenCFD Ltd.
    Copyright (C) 2023-2024 Cineca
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
    Foam::DESModelBase

Description
    Base class for DES models providing an interfaces to DES fields.

SourceFiles
    DESModelBase.C

\*---------------------------------------------------------------------------*/

#ifndef Foam_DESModelBase_H
#define Foam_DESModelBase_H

#include "className.H"
#include "tmp.H"
#include "deviceVolFieldsFwd.H"

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

namespace Foam
{

/*---------------------------------------------------------------------------*\
                        class DESModelBase Declaration
\*---------------------------------------------------------------------------*/

class deviceDESModelBase
{
public:

    //- Runtime type information
    ClassName("deviceDESModelBase");

    // Constructors

        //- Constructor
        deviceDESModelBase() noexcept = default;


    //- Destructor
    virtual ~deviceDESModelBase() = default;


    // Public Member Functions

        //- Return the LES field indicator
        virtual tmp<deviceVolScalarField> LESRegion() const = 0;

        //- Return the shielding function
        virtual tmp<deviceVolScalarField> fd() const = 0;

};

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

} // End namespace Foam

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

#endif

// ************************************************************************* //


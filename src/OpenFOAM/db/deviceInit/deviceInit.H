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
    deviceInit

Description
    Abstract interface for device initialization

SourceFiles
    deviceInit.H

\*---------------------------------------------------------------------------*/

#ifndef device_Init_H
#define device_Init_H

#include "typeInfo.H"

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

namespace Foam
{

/*---------------------------------------------------------------------------*\
                           Class deviceInit Declaration
\*---------------------------------------------------------------------------*/

class deviceInit
{
private:
    // Unique instance of this class
    static deviceInit* instance;

public:
    // Static Data
    ClassName("deviceInit");

    // Default Constructor
    deviceInit() = default;

    // No copy constructor
    deviceInit(deviceInit &other) = delete;

    // Selector
    static deviceInit* New();
    
    // Destructor
    virtual ~deviceInit() = default;

    /* Static access method. */
    static deviceInit* getInstance();
};

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

} // End namespace Foam

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

#endif

// ************************************************************************* //

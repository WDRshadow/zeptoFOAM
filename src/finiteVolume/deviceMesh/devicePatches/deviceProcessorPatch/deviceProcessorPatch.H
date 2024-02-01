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
    class deviceProcessorPatch

Description
    Definition of an object used to handle the data needed to define a
    a single boundary processor patch.

SourceFiles
    deviceProcessorPatch.H
    deviceProcessorPatch.C
*/

#ifndef device_Processor_Patch_H
#define device_Processor_Patch_H

#include "devicePatch.H"
#include "label.H"
#include "word.H"
// #include "scalar.H"
// #include "vector.H"
#include "error.H"

namespace Foam
{

/*---------------------------------------------------------------------------*\
                      Class deviceProcessorPatch Declaration
\*---------------------------------------------------------------------------*/

class deviceProcessorPatch
:
    public devicePatch
{

protected:

public:

    // Default constructor for the class
    deviceProcessorPatch();

    // Constructor for the class
    deviceProcessorPatch
    (
       const word& name,
       const word& type,
       label       index,
       label       begin,
       label       end
    );

    // Default destructor for the class
    ~deviceProcessorPatch() = default;
};

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

} // End namespace Foam

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

#endif

// ************************************************************************* //

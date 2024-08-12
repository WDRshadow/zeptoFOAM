/*---------------------------------------------------------------------------*\
  =========                 |
  \\      /  F ield         | OpenFOAM: The Open Source CFD Toolbox
   \\    /   O peration     |
    \\  /    A nd           | www.openfoam.com
     \\/     M anipulation  |
-------------------------------------------------------------------------------
    Copyright (C) 2011-2015 OpenFOAM Foundation
    Copyright (C) 2019-2021 OpenCFD Ltd.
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
    Foam::LESdelta

Description
    Abstract base class for LES deltas

SourceFiles
    LESdelta.C

\*---------------------------------------------------------------------------*/

#ifndef deviceLESdelta_H
#define deviceLESdelta_H

#include "deviceturbulenceModel.H"
#include "deviceVolFieldsFwd.H"
#include "deviceGeometricField.H"
#include "runTimeSelectionTables.H"

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

namespace Foam
{

/*---------------------------------------------------------------------------*\
                          Class LESdelta Declaration
\*---------------------------------------------------------------------------*/

class deviceLESdelta
{
protected:

    // Protected Data

        const deviceturbulenceModel& turbulenceModel_;

        deviceVolScalarField delta_;


    // Protected Member Functions

        //- No copy construct
        deviceLESdelta(const deviceLESdelta&) = delete;

        //- No copy assignment
        void operator=(const deviceLESdelta&) = delete;


public:

    //- Runtime type information
    TypeName("LESdelta");


    // Declare run-time constructor selection table

        declareRunTimeSelectionTable
        (
            autoPtr,
            deviceLESdelta,
            dictionary,
            (
                const word& name,
                const deviceturbulenceModel& turbulence,
                const dictionary& dict
            ),
            (name, turbulence, dict)
        );


    // Constructors

        //- Construct from name, turbulenceModel and dictionary
        deviceLESdelta
        (
            const word& name,
            const deviceturbulenceModel& turbulence
        );


    // Selectors

        //- Return a reference to the selected LES delta
        static autoPtr<deviceLESdelta> New
        (
            const word& name,
            const deviceturbulenceModel& turbulence,
            const dictionary& dict,
            const word& lookupName = "delta"
        );

        //- Return a reference to the selected LES delta
        static autoPtr<deviceLESdelta> New
        (
            const word& name,
            const deviceturbulenceModel& turbulence,
            const dictionary& dict,
            const dictionaryConstructorTableType& additionalConstructors,
            const word& lookupName = "delta"
        );


    //- Destructor
    virtual ~deviceLESdelta() = default;


    // Member Functions

        //- Return turbulenceModel reference
        const deviceturbulenceModel& turbulence() const
        {
            return turbulenceModel_;
        }

        //- Read the LESdelta dictionary
        virtual void read(const dictionary&) = 0;

        // Correct values
        virtual void correct() = 0;


    // Member Operators

        virtual operator const deviceVolScalarField&() const
        {
            return delta_;
        }
};


// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

} // End namespace Foam

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

#endif

// ************************************************************************* //

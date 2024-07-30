/*---------------------------------------------------------------------------*\
  =========                 |
  \\      /  F ield         | OpenFOAM: The Open Source CFD Toolbox
   \\    /   O peration     |
    \\  /    A nd           | www.openfoam.com
     \\/     M anipulation  |
-------------------------------------------------------------------------------
    Copyright (C) 2011-2013 OpenFOAM Foundation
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
    Foam::transportModel

Description
    Base-class for all transport models used by the incompressible turbulence
    models.

SourceFiles
    transportModel.C

\*---------------------------------------------------------------------------*/

#ifndef deviceTransportModel_H
#define deviceTransportModel_H

#include "devicePrimitiveFieldsFwd.H"
#include "deviceVolFieldsFwd.H"
#include "deviceSurfaceFieldsFwd.H"

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

namespace Foam
{

/*---------------------------------------------------------------------------*\
                Class deviceTransportModel Declaration
\*---------------------------------------------------------------------------*/

class deviceTransportModel
{
    // Private Member Functions

        //- No copy construct
        deviceTransportModel(const deviceTransportModel&) = delete;

        //- No copy assignment
        void operator=(const deviceTransportModel&) = delete;


public:

    //- Runtime type information
    TypeName("transportModel");


    // Constructors

        //- Construct from components
        deviceTransportModel
        ();


    //- Destructor
    virtual ~deviceTransportModel();


    // Member Functions

        //- Return the laminar viscosity
        virtual tmp<deviceVolScalarField> nu() const = 0;

        //- Return the laminar viscosity for patch
        virtual tmp<deviceScalarField> nu(const label patchi) const = 0;

        //- Correct the laminar viscosity
        virtual void correct() = 0;

        //- Read transportProperties dictionary
        virtual bool read() = 0;
};


// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

} // End namespace Foam

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

#endif

// ************************************************************************* //

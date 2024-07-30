/*---------------------------------------------------------------------------*\
  =========                 |
  \\      /  F ield         | OpenFOAM: The Open Source CFD Toolbox
   \\    /   O peration     |
    \\  /    A nd           | www.openfoam.com
     \\/     M anipulation  |
-------------------------------------------------------------------------------
    Copyright (C) 2011 OpenFOAM Foundation
    Copyright (C) 2019 OpenCFD Ltd.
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

Namespace
    Foam::viscosityModels

Description
    A namespace for various incompressible viscosityModel implementations.

Class
    Foam::viscosityModel

Description
    An abstract base class for incompressible viscosityModels.

    The strain rate is defined by:

        mag(symm(grad(U)))


SourceFiles
    viscosityModel.C
    viscosityModelNew.C

\*---------------------------------------------------------------------------*/

#ifndef deviceViscosityModel_H
#define deviceViscosityModel_H

#include "dictionary.H"
#include "deviceVolFieldsFwd.H"
#include "deviceSurfaceFieldsFwd.H"
#include "devicePrimitiveFieldsFwd.H"
#include "dimensionedScalar.H"
#include "runTimeSelectionTables.H"

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

namespace Foam
{

/*---------------------------------------------------------------------------*\
                Class deviceViscosityModel Declaration
\*---------------------------------------------------------------------------*/

class deviceViscosityModel
{

protected:

    // Protected data

        word name_;
        dictionary viscosityProperties_;

        const deviceVolVectorField& U_;
        const deviceSurfaceScalarField& phi_;


    // Private Member Functions

        //- No copy construct
        deviceViscosityModel(const deviceViscosityModel&) = delete;

        //- No copy assignment
        void operator=(const deviceViscosityModel&) = delete;


public:

    //- Runtime type information
    TypeName("viscosityModel");


    // Declare run-time constructor selection table

        declareRunTimeSelectionTable
        (
            autoPtr,
            deviceViscosityModel,
            dictionary,
            (
                const word& name,
                const dictionary& viscosityProperties,
                const deviceVolVectorField& U,
                const deviceSurfaceScalarField& phi
            ),
            (name, viscosityProperties, U, phi)
        );


    // Selectors

        //- Return a reference to the selected viscosity model
        static autoPtr<deviceViscosityModel> New
        (
            const word& name,
            const dictionary& viscosityProperties,
            const deviceVolVectorField& U,
            const deviceSurfaceScalarField& phi
        );


    // Constructors

        //- Construct from components
        deviceViscosityModel
        (
            const word& name,
            const dictionary& viscosityProperties,
            const deviceVolVectorField& U,
            const deviceSurfaceScalarField& phi
        );


    //- Destructor
    virtual ~deviceViscosityModel() = default;


    // Member Functions

        //- Return the phase transport properties dictionary
        const dictionary& viscosityProperties() const
        {
            return viscosityProperties_;
        }

        //- Return the strain rate
        //tmp<deviceVolScalarField> strainRate() const;

        //- Return the laminar viscosity
        virtual tmp<deviceVolScalarField> nu() const = 0;

        //- Return the laminar viscosity for patch
        virtual tmp<deviceScalarField> nu(const label patchi) const = 0;

        //- Correct the laminar viscosity
        virtual void correct() = 0;

        //- Read transportProperties dictionary
        virtual bool read(const dictionary& viscosityProperties) = 0;
};


// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

} // End namespace Foam

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

#endif

// ************************************************************************* //

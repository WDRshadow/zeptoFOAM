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
    class deviceTurbulenceModel

Description
    Simplified base class to handle turbulence models.

SourceFiles
    deviceTurbulenceModel.H
    deviceTurbulenceModel.C

*/

#include "deviceFvMatricesFwd.H"
#include "fvPatchField.H"
#include "volMesh.H"
#include "deviceVolFieldsFwd.H"
#include "deviceGeometricField.H"
#include "turbulentTransportModel.H"

#ifndef device_Turbulence_Model_H
#define device_Turbulence_Model_H

namespace Foam
{

/*---------------------------------------------------------------------------*\
              Class deviceTurbulenceModel Declaration
\*---------------------------------------------------------------------------*/

class deviceTurbulenceModel
{

protected:

    const deviceVolVectorField& U_;
    deviceVolScalarField nut_;
    deviceVolScalarField nu_;

public:

    // Constructors
    // Construct a specific field boundary definition
    // by explicitly passing all the needed data.
    deviceTurbulenceModel
    (
        const incompressible::turbulenceModel& foamModel,
        const deviceVolVectorField& devU,
        volScalarField& nutFoam
    );

    // Default destructor for the class
    virtual ~deviceTurbulenceModel() = default;

    // Selectors

    //- Return a pointer to a new deviceTurbulenceModel
    static autoPtr<deviceTurbulenceModel> New
    (
        const word& modelType,
        const incompressible::turbulenceModel& foamModel,
        const deviceVolVectorField& devU,
        volScalarField& nutFoam
    );


    // Member functions

    virtual tmp<deviceVolScalarField> nu() const
    {
        return nu_;
    }

    virtual tmp<deviceVolScalarField> nut() const
    {
        return nut_;
    }

    //- Solve the turbulence equations and correct the turbulence viscosity
    virtual void correct() = 0;

    //- Return the source term for the momentum equation
    virtual tmp<deviceFvVectorMatrix> divDevReff
    (
        const deviceVolVectorField& U
    ) = 0;
};


// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

} // End namespace Foam


// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

#endif

// ************************************************************************* //

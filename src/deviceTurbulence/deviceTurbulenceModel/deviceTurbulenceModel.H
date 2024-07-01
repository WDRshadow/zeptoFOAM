/*---------------------------------------------------------------------------*\
-------------------------------------------------------------------------------
    Copyright (C) 2023-2024 CINECA
    Copyright (C) 2013-2015 OpenFOAM Foundation
    Copyright (C) 2019-2023 OpenCFD Ltd.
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

typedef List<tmp<deviceField<scalar>>> deviceNearWallDist;

/*---------------------------------------------------------------------------*\
              Class deviceTurbulenceModel Declaration
\*---------------------------------------------------------------------------*/

class deviceTurbulenceModel
{

protected:

    const deviceVolVectorField& U_;
    deviceVolScalarField nut_;
    deviceVolScalarField nu_;

    //- Near wall distance boundary field
    deviceNearWallDist y_;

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

    //- Return the near wall distances
    const deviceNearWallDist& y() const
    {
        return y_;
    }

    //- Access function to velocity field
    inline const deviceVolVectorField& U() const
    {
        return U_;
    }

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

    //- Validate the turbulence fields after construction
    //  Update derived fields as required
    virtual void validate();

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

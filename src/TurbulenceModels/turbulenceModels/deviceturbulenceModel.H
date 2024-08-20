/*---------------------------------------------------------------------------*\
-------------------------------------------------------------------------------
    Copyright (C) 2013-2015 OpenFOAM Foundation
    Copyright (C) 2019-2023 OpenCFD Ltd.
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
    Foam::turbulenceModel

Group
    grpTurbulence

Description
    Abstract base class for turbulence models (RAS, LES and laminar).

SourceFiles
    turbulenceModel.C

\*---------------------------------------------------------------------------*/

#ifndef Foam_deviceturbulenceModel_H
#define Foam_deviceturbulenceModel_H

#include "IOdictionary.H"
#include "devicePrimitiveFieldsFwd.H"
#include "deviceVolFieldsFwd.H"
#include "deviceSurfaceFieldsFwd.H"
#include "deviceFvMatricesFwd.H"
#include "geometricOneField.H"

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

namespace Foam
{

typedef List<tmp<deviceField<scalar>>> deviceNearWallDist;
// Forward declarations
class deviceMesh;

/*---------------------------------------------------------------------------*\
                           Class turbulenceModel Declaration
\*---------------------------------------------------------------------------*/

class deviceturbulenceModel
:
    public IOdictionary
{

protected:

    // Protected data

        const Time& runTime_;
        const deviceMesh& mesh_;

        const deviceVolVectorField& U_;
        const deviceSurfaceScalarField& alphaRhoPhi_;
        const deviceSurfaceScalarField& phi_;

        //- Near wall distance boundary field
        deviceNearWallDist y_;


private:

    // Private Member Functions

        //- No copy construct
        deviceturbulenceModel(const deviceturbulenceModel&) = delete;

        //- No copy assignment
        void operator=(const deviceturbulenceModel&) = delete;


public:

    //- Runtime type information
    TypeName("turbulenceModel");

    //- Default name of the turbulence properties dictionary
    static const word propertiesName;


    // Constructors

        //- Construct from components
        deviceturbulenceModel
        (
            const deviceVolVectorField& U,
            const deviceSurfaceScalarField& alphaRhoPhi,
            const deviceSurfaceScalarField& phi,
            const word& propertiesName
        );


    //- Destructor
    virtual ~deviceturbulenceModel() = default;


    // Member Functions

        //- Read model coefficients if they have changed
        virtual bool read() = 0;

        const Time& time() const
        {
            return runTime_;
        }

        const deviceMesh& mesh() const
        {
            return mesh_;
        }

        //- Const access to the coefficients dictionary
        virtual const dictionary& coeffDict() const = 0;

        //- Helper function to return the name of the turbulence G field
        inline word GName() const
        {
            return IOobject::scopedName(type(), "G");
        }

        //- Access function to velocity field
        inline const deviceVolVectorField& U() const
        {
            return U_;
        }

        //- Access function to phase flux field
        inline const deviceSurfaceScalarField& alphaRhoPhi() const
        {
            return alphaRhoPhi_;
        }

        //- Return the volumetric flux field
        virtual tmp<deviceSurfaceScalarField> phi() const;

        //- Return the near wall distances
        const deviceNearWallDist& y() const
        {
            return y_;
        }

        //- Return the laminar viscosity
        virtual tmp<deviceVolScalarField> nu() const = 0;

        //- Return the laminar viscosity on patch
        virtual tmp<deviceScalarField> nu(const label patchi) const = 0;

        //- Return the turbulence viscosity
        virtual tmp<deviceVolScalarField> nut() const = 0;

        //- Return the turbulence viscosity on patch
        virtual tmp<deviceScalarField> nut(const label patchi) const = 0;

        //- Return the effective viscosity
        virtual tmp<deviceVolScalarField> nuEff() const = 0;

        //- Return the effective viscosity on patch
        virtual tmp<deviceScalarField> nuEff(const label patchi) const = 0;

        //- Return the laminar dynamic viscosity
        virtual tmp<deviceVolScalarField> mu() const = 0;

        //- Return the laminar dynamic viscosity on patch
        virtual tmp<deviceScalarField> mu(const label patchi) const = 0;

        //- Return the turbulence dynamic viscosity
        virtual tmp<deviceVolScalarField> mut() const = 0;

        //- Return the turbulence dynamic viscosity on patch
        virtual tmp<deviceScalarField> mut(const label patchi) const = 0;

        //- Return the effective dynamic viscosity
        virtual tmp<deviceVolScalarField> muEff() const = 0;

        //- Return the effective dynamic viscosity on patch
        virtual tmp<deviceScalarField> muEff(const label patchi) const = 0;

        //- Return the turbulence kinetic energy
        virtual tmp<deviceVolScalarField> k() const = 0;

        //- Return the turbulence kinetic energy dissipation rate
        virtual tmp<deviceVolScalarField> epsilon() const = 0;

        //- Return the specific dissipation rate
        virtual tmp<deviceVolScalarField> omega() const = 0;

        //- Return turbulent kinetic energy production contribution
        /*  NOTE: provisorial function because no deviceGeometricField
                  in the FOAM registry */
        virtual tmp<deviceVolScalarField> G() const = 0;

        ////- Return the Reynolds stress tensor
        //virtual tmp<volSymmTensorField> R() const = 0;

        //- Validate the turbulence fields after construction
        //  Update derived fields as required
        virtual void validate();

        //- Solve the turbulence equations and correct the turbulence viscosity
        virtual void correct() = 0;
};


// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

} // End namespace Foam

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

#endif

// ************************************************************************* //

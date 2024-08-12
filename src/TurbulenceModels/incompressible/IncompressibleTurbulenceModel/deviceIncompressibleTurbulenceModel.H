/*---------------------------------------------------------------------------*\
  =========                 |
  \\      /  F ield         | OpenFOAM: The Open Source CFD Toolbox
   \\    /   O peration     |
    \\  /    A nd           | www.openfoam.com
     \\/     M anipulation  |
-------------------------------------------------------------------------------
    Copyright (C) 2013-2016 OpenFOAM Foundation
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

Class
    Foam::IncompressibleTurbulenceModel

Description
    Templated abstract base class for single-phase incompressible
    turbulence models.

SourceFiles
    IncompressibleTurbulenceModel.C

\*---------------------------------------------------------------------------*/

#ifndef deviceIncompressibleTurbulenceModel_H
#define deviceIncompressibleTurbulenceModel_H

#include "deviceTurbulenceModel.H"
#include "deviceincompressibleTurbulenceModel.H"
#include "deviceFvMatrix.H"
#include "deviceFvMatricesFwd.H"

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

namespace Foam
{

/*---------------------------------------------------------------------------*\
               Class deviceIncompressibleTurbulenceModel Declaration
\*---------------------------------------------------------------------------*/

template<class TransportModel>
class deviceIncompressibleTurbulenceModel
:
    public deviceTurbulenceModel
    <
        geometricOneField,
        geometricOneField,
        deviceincompressibleTurbulenceModel,
        TransportModel
    >
{

public:

    typedef geometricOneField alphaField;
    typedef geometricOneField rhoField;
    typedef TransportModel transportModel;


    // Constructors

        //- Construct
        deviceIncompressibleTurbulenceModel
        (
            const word& type,
            const geometricOneField& alpha,
            const geometricOneField& rho,
            const deviceVolVectorField& U,
            const deviceSurfaceScalarField& alphaRhoPhi,
            const deviceSurfaceScalarField& phi,
            const TransportModel& transport,
            const word& propertiesName
        );


    // Selectors

        //- Return a reference to the selected turbulence model
        static autoPtr<deviceIncompressibleTurbulenceModel> New
        (
            const deviceVolVectorField& U,
            const deviceSurfaceScalarField& phi,
            const TransportModel& transportModel,
            const word& propertiesName = deviceturbulenceModel::propertiesName
        );


    //- Destructor
    virtual ~deviceIncompressibleTurbulenceModel() = default;


    // Member Functions

        ////- Return the effective stress tensor
        //virtual tmp<volSymmTensorField> devReff() const;

        ////- Return the effective stress tensor based on a given velocity field
        //virtual tmp<volSymmTensorField> devReff
        //(
        //    const volVectorField& U
        //) const;

        //- Return the source term for the momentum equation
        virtual tmp<deviceFvVectorMatrix> divDevReff(deviceVolVectorField& U) const;

        ////- Return the effective stress tensor
        //virtual tmp<volSymmTensorField> devRhoReff() const;

        ////- Return the effective stress tensor based on a given velocity field
        //virtual tmp<volSymmTensorField> devRhoReff
        //(
        //    const volVectorField& U
        //) const;

        //- Return the source term for the momentum equation
        virtual tmp<deviceFvVectorMatrix> divDevRhoReff(deviceVolVectorField& U) const;

        //- Return the source term for the momentum equation
        virtual tmp<deviceFvVectorMatrix> divDevRhoReff
        (
            const deviceVolScalarField& rho,
            deviceVolVectorField& U
        ) const;
};


// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

} // End namespace Foam

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

#ifdef NoRepository
    #include "deviceIncompressibleTurbulenceModel.C"
#endif

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

#endif

// ************************************************************************* //

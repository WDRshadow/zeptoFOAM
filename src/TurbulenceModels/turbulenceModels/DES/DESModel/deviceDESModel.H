/*---------------------------------------------------------------------------*\
-------------------------------------------------------------------------------
    Copyright (C) 2012-2015 OpenFOAM Foundation
    Copyright (C) 2022 Upstream CFD GmbH
    Copyright (C) 2016, 2022 OpenCFD Ltd.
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
    Foam::LESModels::deviceDESModel

Description
    Templated abstract base class for DES models

SourceFiles
    deviceDESModel.C

\*---------------------------------------------------------------------------*/

#ifndef LESModels_deviceDESModel_H
#define LESModels_deviceDESModel_H

#include "deviceDESModelBase.H"
#include "deviceDESModelExecutor.H"

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

namespace Foam
{

namespace LESModels
{

/*---------------------------------------------------------------------------*\
                          Class deviceDESModel Declaration
\*---------------------------------------------------------------------------*/

template<class BasicTurbulenceModel>
class deviceDESModel
:
    public deviceDESModelBase,
    public deviceLESeddyViscosity<BasicTurbulenceModel>
{
    // Executor associated with deviceDESModel. (CPU, GPU, openMP, etc.)
    static deviceDESModelExecutor exec_;

    // Private Member Functions

        //- No copy construct
        deviceDESModel(const deviceDESModel&) = delete;

        //- No copy assignment
        void operator=(const deviceDESModel&) = delete;


protected:

    // Protected Data

        //- Model-specific transition constant
        dimensionedScalar Ctrans_;


public:

    typedef typename BasicTurbulenceModel::alphaField alphaField;
    typedef typename BasicTurbulenceModel::rhoField rhoField;
    typedef typename BasicTurbulenceModel::transportModel transportModel;

    // Constructors

        //- Construct from components
        deviceDESModel
        (
            const word& type,
            const alphaField& alpha,
            const rhoField& rho,
            const deviceVolVectorField& U,
            const deviceSurfaceScalarField& alphaRhoPhi,
            const deviceSurfaceScalarField& phi,
            const transportModel& transport,
            const word& propertiesName = deviceturbulenceModel::propertiesName
        );


    //- Destructor
    virtual ~deviceDESModel() = default;


    // Public Member Functions

        //- Re-read model coefficients if they have changed
        virtual bool read();

        //- Return the LES field indicator
        virtual tmp<deviceVolScalarField> LESRegion() const = 0;

        //- Return modified strain rate
        static tmp<deviceVolScalarField> Ssigma
        (
            const deviceVolTensorField& gradU,
            const dimensionedScalar& coeff
        );

        //- Return modified strain rate
        //  Note: uses Ctrans_ coefficient
        virtual tmp<deviceVolScalarField> Ssigma(const deviceVolTensorField& gradU) const;

        //- Return the shielding function
        virtual tmp<deviceVolScalarField> fd() const;
};


// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

} // End namespace LESModels
} // End namespace Foam

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

#ifdef NoRepository
    #include "deviceDESModel.C"
#endif

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

#endif

// ************************************************************************* //

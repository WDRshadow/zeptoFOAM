/*---------------------------------------------------------------------------*\
-------------------------------------------------------------------------------
    Copyright (C) 2015 OpenFOAM Foundation
    Copyright (C) 2016-2019 OpenCFD Ltd.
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
    Foam::LESModels::devicekOmegaSSTDES

Group
    grpDESTurbulence

Description
    k-omega-SST DES turbulence model for incompressible and compressible flows.

    Reference:
    \verbatim
        Strelets, M. (2001).
        Detached Eddy Simulation of Massively Separated Flows.
        39th AIAA Aerospace Sciences Meeting and Exhibit, Reno, NV.
    \endverbatim

Note
    The default values of the DES constants implemented are code-specific
    values calibrated for OpenFOAM using decaying isotropic turbulence, and
    hence deviate slightly from the values suggested in the reference
    publication.

SourceFiles
    devicekOmegaSSTDES.C

\*---------------------------------------------------------------------------*/

#ifndef Foam_kOmegaSSTDES_H
#define Foam_kOmegaSSTDES_H

#include "deviceDESModel.H"
#include "devicekOmegaSSTBase.H"
#include "devicekOmegaSSTDESExecutor.H"

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

namespace Foam
{
namespace LESModels
{

/*---------------------------------------------------------------------------*\
                        Class devicekOmegaSSTDES Declaration
\*---------------------------------------------------------------------------*/

template<class BasicTurbulenceModel>
class devicekOmegaSSTDES
:
    public devicekOmegaSSTBase<deviceDESModel<BasicTurbulenceModel>>
{
    // Executor associated with devicekOmegaSSTDES. (CPU, GPU, openMP, etc.)
    static devicekOmegaSSTDESExecutor exec_;

    // Private Member Functions

        //- No copy construct
        devicekOmegaSSTDES(const devicekOmegaSSTDES&) = delete;

        //- No copy assignment
        void operator=(const devicekOmegaSSTDES&) = delete;


protected:

    // Protected Data

        //- Switch to activate grey-area enhanced sigma-(D)DES
        Switch useSigma_;

        // Model coefficients

            dimensionedScalar kappa_;

            //- DES coefficients
            dimensionedScalar CDESkom_;
            dimensionedScalar CDESkeps_;


    // Protected Member Functions

        //- Blending for CDES parameter
        virtual tmp<deviceVolScalarField> CDES(const deviceVolScalarField& F1) const
        {
            return this->blend(F1, CDESkom_, CDESkeps_);
        }

        virtual void correctNut(const deviceVolScalarField& S2);
        virtual void correctNut();

        tmp<deviceVolScalarField> r
        (
            const deviceVolScalarField& nur,
            const deviceVolScalarField& magGradU
        ) const;

        //- Return square of strain rate
        virtual tmp<deviceVolScalarField> S2
        (
            const deviceVolTensorField& gradU
        ) const;

        //- Return length scale
        virtual tmp<deviceVolScalarField> dTilda
        (
            const deviceVolScalarField& magGradU,
            const deviceVolScalarField& CDES
        ) const;

        //- Return epsilon/k
        virtual tmp<deviceField<scalar>> epsilonByk
        (
            const deviceVolScalarField& F1,
            const deviceVolTensorField& gradU
        ) const;

        //- Return (G/nu)_0
        virtual tmp<deviceField<scalar>> GbyNu0
        (
            const deviceVolTensorField& gradU,
            const deviceVolScalarField& S2
        ) const;

        //- Return G/nu
        virtual tmp<deviceField<scalar>> GbyNu
        (
            const deviceField<scalar>& GbyNu0,
            const deviceField<scalar>& F2,
            const deviceField<scalar>& S2
        ) const;


public:

    typedef typename BasicTurbulenceModel::alphaField alphaField;
    typedef typename BasicTurbulenceModel::rhoField rhoField;
    typedef typename BasicTurbulenceModel::transportModel transportModel;


    //- Runtime type information
    TypeName("kOmegaSSTDES");


    // Constructors

        //- Construct from components
        devicekOmegaSSTDES
        (
            const alphaField& alpha,
            const rhoField& rho,
            const deviceVolVectorField& U,
            const deviceSurfaceScalarField& alphaRhoPhi,
            const deviceSurfaceScalarField& phi,
            const transportModel& transport,
            const word& propertiesName = deviceturbulenceModel::propertiesName,
            const word& type = typeName
        );


    //- Destructor
    virtual ~devicekOmegaSSTDES() = default;


    // Member Functions

        //- Re-read model coefficients if they have changed
        virtual bool read();

        //- RAS length scale
        virtual tmp<deviceVolScalarField> lengthScaleRAS() const;

        //- LES length scale
        virtual tmp<deviceVolScalarField> lengthScaleLES
        (
            const deviceVolScalarField& CDES
        ) const;

        //- Return the LES field indicator
        virtual tmp<deviceVolScalarField> LESRegion() const;
};


// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

} // End namespace LESModels
} // End namespace Foam

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //
#ifdef NoRepository
    #include "devicekOmegaSSTDES.C"
#endif

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //
#endif

// ************************************************************************* //

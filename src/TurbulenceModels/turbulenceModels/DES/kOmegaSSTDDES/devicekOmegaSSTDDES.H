/*---------------------------------------------------------------------------*\
-------------------------------------------------------------------------------
    Copyright (C) 2015 OpenFOAM Foundation
    Copyright (C) 2022 Upstream CFD GmbH
    Copyright (C) 2019, 2022 OpenCFD Ltd.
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
    Foam::LESModels::devicekOmegaSSTDDES

Group
    grpDESTurbulence

Description
    k-omega-SST DDES turbulence model for incompressible and compressible flows.

    Reference:
    \verbatim
        Gritskevich, M. S., Garbaruk, A. V.,
        Schütze, J., & Menter, F. R. (2012).
        Development of DDES and IDDES formulations for
        the k-ω shear stress transport model.
        Flow, turbulence and combustion, 88(3), 431-449.
        DOI:10.1007/s10494-011-9378-4
    \endverbatim

SourceFiles
    devicekOmegaSSTDDES.C

\*---------------------------------------------------------------------------*/

#ifndef Foam_devicekOmegaSSTDDES_H
#define Foam_devicekOmegaSSTDDES_H

#include "devicekOmegaSSTDES.H"
#include "devicekOmegaSSTDDESExecutor.H"

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

namespace Foam
{
namespace LESModels
{

/*---------------------------------------------------------------------------*\
                        Class devicekOmegaSSTDDES Declaration
\*---------------------------------------------------------------------------*/

template<class BasicTurbulenceModel>
class devicekOmegaSSTDDES
:
    public devicekOmegaSSTDES<BasicTurbulenceModel>
{

    // Executor associated with devicekOmegaSSTDDES. (CPU, GPU, openMP, etc.)
    static devicekOmegaSSTDDESExecutor exec_;

    // Private Member Functions

        //- Return the shielding function field
        tmp<deviceVolScalarField> fd(const deviceVolScalarField& magGradU) const;

        //- No copy construct
        devicekOmegaSSTDDES(const devicekOmegaSSTDDES&) = delete;

        //- No copy assignment
        void operator=(const devicekOmegaSSTDDES&) = delete;

protected:

    // Protected Data

        // Model coefficients

            dimensionedScalar Cd1_;
            dimensionedScalar Cd2_;


    // Protected Member Functions

        //- Return square of strain rate
        virtual tmp<deviceVolScalarField> S2
        (
            const deviceVolTensorField& gradU
        ) const;

        //- Length scale
        virtual tmp<deviceVolScalarField> dTilda
        (
            const deviceVolScalarField& magGradU,
            const deviceVolScalarField& CDES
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
    TypeName("kOmegaSSTDDES");


    // Constructors

        //- Construct from components
        devicekOmegaSSTDDES
        (
            const alphaField& alpha,
            const rhoField& rho,
            const deviceVolVectorField& U,
            const deviceSurfaceScalarField& alphaRhoPhi,
            const deviceSurfaceScalarField& phi,
            const transportModel& transport,
            const word& propertiesName = turbulenceModel::propertiesName,
            const word& type = typeName
        );


    //- Destructor
    virtual ~devicekOmegaSSTDDES() = default;


    // Member Functions

        //- Re-read model coefficients if they have changed
        virtual bool read();

        //- Return the shielding function
        virtual tmp<deviceVolScalarField> fd() const;
};


// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

} // End namespace LESModels
} // End namespace Foam

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

#ifdef NoRepository
    #include "devicekOmegaSSTDDES.C"
#endif

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

#endif

// ************************************************************************* //

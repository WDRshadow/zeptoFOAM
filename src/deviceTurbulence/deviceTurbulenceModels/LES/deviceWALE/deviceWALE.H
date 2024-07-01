/*---------------------------------------------------------------------------*\
-------------------------------------------------------------------------------
    Copyright (C) 2023-2024 CINECA
    Copyright (C) 2015-2016 OpenFOAM Foundation
    Copyright (C) 2019-2021 OpenCFD Ltd.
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
    class deviceWALE

Description
    The Wall-adapting local eddy-viscosity (WALE) SGS model.

    Reference:
    \verbatim
        Nicoud, F., & Ducros, F. (1999).
        Subgrid-scale stress modelling based on the square of the velocity
        gradient tensor.
        Flow, Turbulence and Combustion, 62(3), 183-200.
    \endverbatim

    The default model coefficients are
    \verbatim
        WALECoeffs
        {
            Ck                  0.094;
            Ce                  1.048;e
            Cw                  0.325;
        }
    \endverbatim

SourceFiles
    deviceWALE.H
    deviceWALE.C

*/

#include "deviceTurbulenceModel.H"
#include "incompressibleTurbulenceModel.H"
#include "WALE.H"
#include "deviceWALEExecutor.H"

#ifndef device_WALE_H
#define device_WALE_H

namespace Foam
{

// Forward Declarations
class deviceTurbulenceModel;

/*---------------------------------------------------------------------------*\
              Class deviceWALE Declaration
\*---------------------------------------------------------------------------*/

class deviceWALE
:
    public deviceTurbulenceModel
{

private:

    // Executor associated with deviceWALE. (CPU, GPU, openMP, etc.)
    static deviceWALEExecutor exec_;

    static constexpr scalar Ck_ = 0.094;
    static constexpr scalar Cw_ = 0.325;

    //- Hardcoded delta. WARNING -> not corrected (moving mesh)
    deviceVolScalarField delta_;

public:

    // Construct a specific field boundary definition by explicitly
    // passing all the needed data.
    deviceWALE
    (
        const incompressible::turbulenceModel& foamModel,
        const deviceVolVectorField& devU,
        volScalarField& nutFoam
    );

    // Default destructor for the class
    ~deviceWALE();

    // Member functions
    //- Return the effective viscosity
    tmp<deviceVolScalarField> nuEff() const
    {
        return tmp<deviceVolScalarField>
        (
            new deviceVolScalarField
            (
                this->nut() + this->nu()
            )
        );
    }

    //- Return SGS kinetic energy
    //  calculated from the given velocity gradient
    tmp<deviceVolScalarField> k(const deviceVolTensorField& gradU) const;

    //- Return the deviatoric symmetric part of the square of the given
    //  velocity gradient field
    tmp<deviceVolTensorField> Sd(const deviceVolTensorField& gradU) const;

    //- Validate the turbulence fields after construction
    //  Update turbulence viscosity and other derived fields as requires
    virtual void validate();

    //- Solve the turbulence equations and correct the turbulence viscosity
    virtual void correct();

    //- Return the source term for the momentum equation
    virtual tmp<deviceFvVectorMatrix> divDevReff(const deviceVolVectorField& U);

    //- Update the SGS eddy-viscosity
    void correctNut();

    //- Access function to filter width
    inline const deviceVolScalarField& delta() const
    {
        return delta_;
    }

};

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

} // End namespace Foam

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

#ifdef NoRepository
    #include "deviceWALE.C"
#endif

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

#endif

// ************************************************************************* //

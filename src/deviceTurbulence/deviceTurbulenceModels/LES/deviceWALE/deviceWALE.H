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

#include "devicefvm.H"
#include "devicefvc.H"
#include "deviceTurbulenceModel.H"
#include "incompressibleTurbulenceModel.H"
#include "WALE.H"
#ifdef have_cuda
#include "cudaField.H"
#else
#include "cpuField.H"
#endif

#ifndef device_WALE_H
#define device_WALE_H

namespace Foam
{

// Forward Declarations
template <template<class> class deviceField>
class deviceTurbulenceModel;

/*---------------------------------------------------------------------------*\
              Class deviceWALE Declaration
\*---------------------------------------------------------------------------*/

template <template<class> class deviceField>
class deviceWALE
:
    public deviceTurbulenceModel<deviceField>
{

private:

	static constexpr scalar Ck_ = 0.094;
    static constexpr scalar Cw_ = 0.325;

    //- Hardcoded delta. WARNING -> not corrected (moving mesh)
    deviceVolumeField<deviceField,scalar> delta_;

public:

    // Construct a specific field boundary definition by explicitly
    // passing all the needed data.
    deviceWALE
    (
        const incompressible::turbulenceModel& foamModel,
	    const deviceVolumeField<deviceField,vector>& devU,
		volScalarField& nutFoam
    );

    // Default destructor for the class
    ~deviceWALE();

    // Member functions
    //- Return the effective viscosity
    tmp<deviceVolumeField<deviceField,scalar>> nuEff() const
    {
        return tmp<deviceVolumeField<deviceField,scalar>>
        (
            new deviceVolumeField<deviceField,scalar>
            (
                this->nut() + this->nu()
            )
        );
    }

    //- Return SGS kinetic energy
    //  calculated from the given velocity gradient
    tmp<deviceVolumeField<deviceField,scalar>> k(const deviceVolumeField<deviceField,tensor>& gradU) const;

    //- Return the deviatoric symmetric part of the square of the given
    //  velocity gradient field
    tmp<deviceVolumeField<deviceField,tensor>> Sd(const deviceVolumeField<deviceField,tensor>& gradU) const;

    //- Solve the turbulence equations and correct the turbulence viscosity
    virtual void correct();

    //- Return the source term for the momentum equation
    virtual tmp<deviceFvMatrix<deviceField,vector>> divDevReff(const deviceVolumeField<deviceField,vector>& U);

    //- Update the SGS eddy-viscosity
    void correctNut();

    //- Access function to filter width
    inline const deviceVolumeField<deviceField,scalar>& delta() const
    {
        return delta_;
    }

};

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

} // End namespace Foam

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

#endif

// ************************************************************************* //

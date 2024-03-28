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
#include "deviceFvMatrix.H"
#include "turbulentTransportModel.H"

#ifdef have_cuda
#include "cudaField.H"
#else
#include "cpuField.H"
#endif

#ifndef device_Turbulence_Model_H
#define device_Turbulence_Model_H

namespace Foam
{

/*---------------------------------------------------------------------------*\
              Class deviceTurbulenceModel Declaration
\*---------------------------------------------------------------------------*/

template <template<class> class deviceField>
class deviceTurbulenceModel
{

protected:

    const deviceVolumeField<deviceField,vector>& U_;
	deviceVolumeField<deviceField,scalar> nut_;
	deviceVolumeField<deviceField,scalar> nu_;

public:

    // Constructors
    // Construct a specific field boundary definition
    // by explicitly passing all the needed data.
    deviceTurbulenceModel
    (
        const incompressible::turbulenceModel& foamModel,
	    const deviceVolumeField<deviceField,vector>& devU,
		volScalarField& nutFoam
    );

    // Default destructor for the class
    virtual ~deviceTurbulenceModel() = default;

    // Selectors

    //- Return a pointer to a new deviceTurbulenceModel
    static autoPtr<deviceTurbulenceModel<deviceField>> New
    (
        const word& modelType,
        const incompressible::turbulenceModel& foamModel,
	    const deviceVolumeField<deviceField,vector>& devU,
		volScalarField& nutFoam
    );


    // Member functions

    virtual tmp<deviceVolumeField<deviceField,scalar>> nu() const
    {
    	return nu_;
    }

    virtual tmp<deviceVolumeField<deviceField,scalar>> nut() const
    {
    	return nut_;
    }

    //- Solve the turbulence equations and correct the turbulence viscosity
    virtual void correct() = 0;

    //- Return the source term for the momentum equation
    virtual tmp<deviceFvMatrix<deviceField,vector>> divDevReff
	(
	    const deviceVolumeField<deviceField,vector>& U
	) = 0;
};


// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

} // End namespace Foam


// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

#endif

// ************************************************************************* //

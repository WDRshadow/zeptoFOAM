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

\*---------------------------------------------------------------------------*/
#include "deviceTurbulenceModel.H"
#include "deviceWALE.H"
#include "tmp.H"


// * * * * * * * * * * * * * * * Constructors  * * * * * * * * * * * * * * * //

// Construct a specific field boundary definition by explicitly passing all the needed data.
template<template<class> class deviceField>
Foam::deviceTurbulenceModel<deviceField>::deviceTurbulenceModel
(
    const incompressible::turbulenceModel& foamModel,
	const deviceVolumeField<deviceField,vector>& devU,
	volScalarField& nutFoam
):
    U_(devU),
	nut_(deviceVolumeField<deviceField,scalar>("nut", devU.mesh(), nutFoam)),
	nu_(deviceVolumeField<deviceField,scalar>("nu", devU.mesh(), 0.0))
{
    //Info << "Copying nut field..." << nl << nl;
    //volScalarField nut(foamModel.nut()());
    //nut_ = deviceVolumeField<deviceField, scalar>("nut", devU.mesh(), nut);

    Info << "Copying nu field..." << nl << nl;
    volScalarField nu(foamModel.nu()());
    nu_ = deviceVolumeField<deviceField, scalar>("nu", devU.mesh(), nu);
}

// Generic patch field constructor
#define newtmpTurbModel(modelType, foamModel, devU)   \
    autoPtr<deviceTurbulenceModel<deviceField>> tmpfield  \
        (                                             \
            new modelType<deviceField>                \
            (                                         \
			    foamModel,                            \
			    devU                                  \
            )                                         \
        );                                            \
    return tmpfield;

// Static constructor method with data source
template <template<class> class deviceField>
Foam::autoPtr<Foam::deviceTurbulenceModel<deviceField>>
Foam::deviceTurbulenceModel<deviceField>::New
(
    const word& modelType,
    const incompressible::turbulenceModel& foamModel,
	const deviceVolumeField<deviceField,vector>& devU,
	volScalarField& nutFoam
)
{
	return autoPtr<deviceTurbulenceModel<deviceField>>(new deviceWALE<deviceField>(foamModel,devU,nutFoam));
    //if (modelType == "WALE")
    //{
    //    newtmpTurbModel(deviceWALE, foamModel, devU)
    //}
    //else
    //{
    //    FatalErrorInFunction << "ERROR: " << modelType <<
    //    " boundary condition is not implemented" << abort(FatalError);
    //    newtmpTurbModel(deviceWALE, foamModel, devU)
    //}
}

// * * * * * * * * * * * *  Public Member Functions * * * * * * * * * * * *  //

template <template<class> class deviceField>
void Foam::deviceTurbulenceModel<deviceField>::correct
(
)
{
	Info << "Hi, I am the dummy correct method of the deviceTurbulence class " << endl;
}

// * * * * * * * * * * * * Private Member Functions  * * * * * * * * * * * * //

// * * * * * * * * * * * * * Non-member functions  * * * * * * * * * * * * * //

// * * * * * * * * * * * * * * * Member Operators  * * * * * * * * * * * * * //

// * * * * * * * * * * * *  Explicit instantiations * * * * * * * * * * * *  //

#ifdef have_cuda
template class Foam::deviceTurbulenceModel<Foam::cudaField>;
#else
template class Foam::deviceTurbulenceModel<Foam::cpuField>;
#endif

// ************************************************************************* //

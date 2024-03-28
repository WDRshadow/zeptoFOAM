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

#include "deviceWALE.H"
#include "singlePhaseTransportModel.H"

typedef typename Foam::TurbulenceModel
		<
		    Foam::geometricOneField,
			Foam::geometricOneField,
			Foam::incompressibleTurbulenceModel,
			Foam::singlePhaseTransportModel
		> origTurbModel;
typedef typename Foam::LESModels::WALE<Foam::LESModel<origTurbModel>> origWALE;

// * * * * * * * * * * * * * * * Constructors  * * * * * * * * * * * * * * * //

// Construct a specific field boundary definition by explicitly
// passing all the needed data.
template <template<class> class deviceField>
Foam::deviceWALE<deviceField>::deviceWALE
(
    const incompressible::turbulenceModel& foamModel,
	const deviceVolumeField<deviceField,vector>& devU,
	volScalarField& nutFoam
):
    Foam::deviceTurbulenceModel<deviceField>::deviceTurbulenceModel
    (
        foamModel,
		devU,
		nutFoam
    ),
	delta_(deviceVolumeField<deviceField,scalar>("delta",devU.mesh(),0.0))
{
    dictionary LESDict = foamModel.subOrEmptyDict("LES");
    autoPtr<Foam::LESdelta> delta
	(
        LESdelta::New
        (
            "dummydelta",
            foamModel,
            LESDict
        )
	);
    volScalarField deltaTmp = delta();
	delta_ = deviceVolumeField<deviceField,scalar>(word("delta"), devU.mesh(), deltaTmp);
}

// Default destructor for the class
template <template<class> class deviceField>
Foam::deviceWALE<deviceField>::~deviceWALE()
{
}

// * * * * * * * * * * * *  Public Member Functions * * * * * * * * * * * *  //

template <template<class> class deviceField>
void Foam::deviceWALE<deviceField>::correct
(
)
{
	Foam::deviceTurbulenceModel<deviceField>::correct();
    correctNut();
}

// * * * * * * * * * * * * Private Member Functions  * * * * * * * * * * * * //

// * * * * * * * * * * * * * Non-member functions  * * * * * * * * * * * * * //

// * * * * * * * * * * * *  Explicit instantiations * * * * * * * * * * * *  //

// ************************************************************************* //

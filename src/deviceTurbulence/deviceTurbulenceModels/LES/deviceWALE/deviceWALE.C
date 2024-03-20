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
	const deviceVolumeField<deviceField,vector>& devU
):
    Foam::deviceTurbulenceModel<deviceField>::deviceTurbulenceModel
    (
        foamModel,
		devU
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
Foam::tmp<Foam::deviceVolumeField<deviceField,Foam::tensor>> Foam::deviceWALE<deviceField>::Sd
(
    const deviceVolumeField<deviceField,tensor>& gradU
) const
{
	NotImplemented;
	return tmp<deviceVolumeField<deviceField,tensor>>();
    //return devSymm(gradU & gradU);
}

template <template<class> class deviceField>
Foam::tmp<Foam::deviceVolumeField<deviceField,Foam::scalar>> Foam::deviceWALE<deviceField>::k
(
    const deviceVolumeField<deviceField,tensor>& gradU
) const
{
	NotImplemented;
	return tmp<deviceVolumeField<deviceField,scalar>>();
    //deviceVolumeField<deviceField,scalar> magSqrSd(magSqr(Sd(gradU)));

    //return tmp<deviceVolumeField<deviceField,scalar>>
    //(
    //    new deviceVolumeField<deviceField,scalar>
    //    (
    //        sqr(sqr(Cw_)*this->delta()/Ck_)*
    //        (
    //            pow3(magSqrSd)
    //           /(
    //               sqr
    //               (
    //                   pow(magSqr(symm(gradU)), 5.0/2.0)
    //                 + pow(magSqrSd, 5.0/4.0)
    //               )
    //             + SMALL
    //           )
    //        )
    //    )
    //);
}

template <template<class> class deviceField>
Foam::tmp<Foam::deviceFvMatrix<deviceField,Foam::vector>> Foam::deviceWALE<deviceField>::divDevReff
(
    const deviceVolumeField<deviceField,vector>& U
)
{
	NotImplemented;
	return tmp<deviceFvMatrix<deviceField,vector>>();
    //return
    //(
    //  - fvc::div(this->nuEff()*dev2(T(fvc::grad(U))))
    //  - fvm::laplacian(this->nuEff(), U)
    //);
}

template <template<class> class deviceField>
void Foam::deviceWALE<deviceField>::correct
(
)
{
	Foam::deviceTurbulenceModel<deviceField>::correct();
    correctNut();
}

template <template<class> class deviceField>
void Foam::deviceWALE<deviceField>::correctNut()
{
	NotImplemented;
    //this->nut_ = Ck_*this->delta()*sqrt(this->k(fvc::grad(this->U_)));
    //this->nut_.correctBoundaryConditions();

    //BasicTurbulenceModel::correctNut();
}
// * * * * * * * * * * * * Private Member Functions  * * * * * * * * * * * * //

// * * * * * * * * * * * * * Non-member functions  * * * * * * * * * * * * * //

// * * * * * * * * * * * *  Explicit instantiations * * * * * * * * * * * *  //

#ifdef have_cuda
template class Foam::deviceWALE<Foam::cudaField>;
#else
template class Foam::deviceWALE<Foam::cpuField>;
#endif

// ************************************************************************* //

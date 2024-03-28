/*---------------------------------------------------------------------------*\
  =========                 |
  \\      /  F ield         | OpenFOAM: The Open Source CFD Toolbox
   \\    /   O peration     |
    \\  /    A nd           | www.openfoam.com
     \\/     M anipulation  |
-------------------------------------------------------------------------------
    Copyright (C) 2011-2017 OpenFOAM Foundation
    Copyright (C) 2016-2022 OpenCFD Ltd.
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

#include "global.cuh"
#include "kernels.H"
#include "deviceWALE.C"

// * * * * * * * * * * * *  Public Member Functions * * * * * * * * * * * *  //
Foam::tmp<Foam::deviceVolumeField<Foam::tensor>> Foam::deviceWALE::Sd
(
    const deviceVolumeField<tensor>& gradU
) const
{
	NotImplemented;
	return tmp<deviceVolumeField<tensor>>();
    //return devSymm(gradU & gradU);
}

Foam::tmp<Foam::deviceVolumeField<Foam::scalar>> Foam::deviceWALE::k
(
    const deviceVolumeField<tensor>& gradU
) const
{
	NotImplemented;
	return tmp<deviceVolumeField<scalar>>();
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

Foam::tmp<Foam::deviceFvMatrix<Foam::vector>> Foam::deviceWALE::divDevReff
(
    const deviceVolumeField<vector>& U
)
{
    //return
    //(
    //  - devicefvc::div(this->nuEff()*dev2(T(fvc::grad(U))))
    //  - devicefvm::laplacian(this->nuEff(), U)
    //);
}

void Foam::deviceWALE::correctNut()
{
	NotImplemented;
    //this->nut_ = Ck_*this->delta()*sqrt(this->k(fvc::grad(this->U_)));
    //this->nut_.correctBoundaryConditions();

    //BasicTurbulenceModel::correctNut();
}

// * * * * * * * * * * * *  Explicit instantiations * * * * * * * * * * * *  //

// ************************************************************************* //

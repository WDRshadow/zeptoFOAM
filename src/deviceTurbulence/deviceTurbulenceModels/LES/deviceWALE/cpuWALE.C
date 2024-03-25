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

#include "deviceWALE.C"
#include "cpuField.H"
#include "kernels.H"
#include "deviceTransform.H"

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
    deviceVolumeField<deviceField,tensor> divArg("(nuEff*dev2(T(grad(U))))", U.mesh(), tensor());
    tmp<deviceVolumeField<deviceField,scalar>> nuEff(this->nuEff());
    const tmp<deviceVolumeField<deviceField,tensor>> gradU(devicefvc::grad(U));
    label internalSize = U.internalField().size();
    label numPatches = U.boundaryField().numPatches();

    deviceField<tensor>& divArgInt = divArg.internalField();
    const deviceField<scalar>& nuEffInt = nuEff().internalField();
    const deviceField<tensor>& gradUInt = gradU().internalField();
    for (label inti=0; inti<internalSize; inti++)
    {
        divArgInt[inti] = nuEffInt[inti]*dev2(T(gradUInt[inti]));
    }

    for (label patchi=0; patchi<numPatches; ++patchi)
    {
        deviceField<tensor>& divArgBou = divArg.boundaryField()[patchi];
        const deviceField<scalar>& nuEffBou = nuEff().boundaryField()[patchi];
        const deviceField<tensor>& gradUBou = gradU().boundaryField()[patchi];
        for (label boui=0; boui<divArgBou.size(); boui++)
        {
            divArgBou[boui] = nuEffBou[boui]*dev2(T(gradUBou[boui]));
        }
    }
    return
    (
      - devicefvc::div(divArg)
      - devicefvm::laplacian(this->nuEff()(), U)
      //- devicefvc::div(this->nuEff()*dev2(T(devicefvc::grad(U))))
      //- devicefvm::laplacian(this->nuEff(), U)
    );
}

template <template<class> class deviceField>
void Foam::deviceWALE<deviceField>::correctNut()
{
	NotImplemented;
    //this->nut_ = Ck_*this->delta()*sqrt(this->k(fvc::grad(this->U_)));
    //this->nut_.correctBoundaryConditions();

    //BasicTurbulenceModel::correctNut();
}

// * * * * * * * * * * * *  Explicit instantiations * * * * * * * * * * * *  //

template class Foam::deviceWALE<Foam::cpuField>;
// ************************************************************************* //

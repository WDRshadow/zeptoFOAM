/*---------------------------------------------------------------------------* \
  =========                 |
  \\      /  F ield         | OpenFOAM: The Open Source CFD Toolbox
   \\    /   O peration     |
    \\  /    A nd           | www.openfoam.com
     \\/     M anipulation  |
-------------------------------------------------------------------------------
    Copyright (C) 2011-2018 OpenFOAM Foundation
    Copyright (C) 2023 OpenCFD Ltd.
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

#include "deviceSurfaceInterpolate.H"
#include "deviceEulerDdtScheme.H"
#include "deviceFvMatrix.H"
#include "deviceGeometricField.H"
#include "kernels.H"

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

namespace Foam
{

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

namespace fv
{

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

template<class Type>
tmp<typename deviceEulerDdtScheme<Type>::fluxFieldType>
deviceEulerDdtScheme<Type>::fvcDdtPhiCorr
(
    const deviceGeometricField<Type, fvPatchField, volMesh>& U,
    const fluxFieldType& phi
)
{
    scalar rDeltaT = 1.0/mesh().time().deltaT().value();
    fluxFieldType phiCorr
    (
        phi.oldTime() - devicefvc::dotInterpolate(U.mesh().Sf(), U.oldTime())
    );

    tmp<fluxFieldType> tCorr
    (
        new fluxFieldType
        (
            "ddtCorr(" + U.name() + ',' + phi.name() + ')',
            phiCorr * rDeltaT * this->fvcDdtPhiCoeff(U.oldTime(), phi.oldTime(), phiCorr)

        )
    );

    // tCorr.ref().setOriented();

    return tCorr;
}

template<class Type>
tmp<deviceFvMatrix<Type>>
deviceEulerDdtScheme<Type>::fvmDdt
(
    const deviceGeometricField<Type, fvPatchField, volMesh>& vf
)
{
    tmp<deviceFvMatrix<Type>> tfvm
    (
        new deviceFvMatrix<Type>
        (
            vf
        )
    );

    deviceFvMatrix<Type>& fvm = tfvm.ref();

    scalar rDeltaT = 1.0/mesh().time().deltaTValue();

    fvm.diag() = vf.mesh().V();
    fvm.diag() *= rDeltaT;
    fvm.source() = vf.oldTime().internalField();
    fvm.source() *= fvm.diag();

    return tfvm;
}

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

} // End namespace fv

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

} // End namespace Foam


// ************************************************************************* //

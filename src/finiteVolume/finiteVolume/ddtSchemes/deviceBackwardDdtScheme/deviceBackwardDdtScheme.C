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

#include "deviceBackwardDdtScheme.H"
#include "deviceBackwardDdtSchemeExecutor.H"
#include "deviceSurfaceInterpolate.H"
#include "deviceFvMatrix.H"
#include "deviceGeometricField.H"
#include "kernels.H"

#ifdef have_cuda
template<class Type>Foam::fv::deviceBackwardDdtSchemeExecutor Foam::fv::deviceBackwardDdtScheme<Type>::exec_ = cudaBackwardDdtSchemeExecutor();
#else
template<class Type>Foam::fv::deviceBackwardDdtSchemeExecutor Foam::fv::deviceBackwardDdtScheme<Type>::exec_ = cpuBackwardDdtSchemeExecutor();
#endif

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

namespace Foam
{

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

namespace fv
{


template<class Type>
scalar deviceBackwardDdtScheme<Type>::deltaT_() const
{
    return mesh().time().deltaTValue();
}


template<class Type>
scalar deviceBackwardDdtScheme<Type>::deltaT0_() const
{
    return mesh().time().deltaT0Value();
}


template<class Type>
template<class GeoField>
scalar deviceBackwardDdtScheme<Type>::deltaT0_(const GeoField& vf) const
{
    if (mesh().time().timeIndex() < 2)
    {
        return GREAT;
    }
    else
    {
        return deltaT0_();
    }
}

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

template<class Type>
tmp<typename deviceBackwardDdtScheme<Type>::fluxFieldType>
deviceBackwardDdtScheme<Type>::fvcDdtPhiCorr
(
    const deviceGeometricField<Type, fvPatchField, volMesh>& U,
    const fluxFieldType& phi
)
{
    scalar rDeltaT = 1.0/mesh().time().deltaT().value();

    scalar deltaT = deltaT_();
    scalar deltaT0 = deltaT0_(U);

    const scalar coefft   = 1 + deltaT/(deltaT + deltaT0);
    const scalar coefft00 = deltaT*deltaT/(deltaT0*(deltaT + deltaT0));
    const scalar coefft0  = coefft + coefft00;

    fluxFieldType phiCorr
    (
        (phi.oldTime()*coefft0 - phi.oldTime().oldTime()*coefft00) -
        devicefvc::dotInterpolate
        (
            U.mesh().Sf(),U.oldTime()*coefft0 - U.oldTime().oldTime()*coefft00
        )
    );

    tmp<fluxFieldType> tCorr
    (
        new fluxFieldType
        (
            "ddtCorr(" + U.name() + ',' + phi.name() + ')',
            phiCorr * rDeltaT * this->fvcDdtPhiCoeff(U.oldTime(), phi.oldTime())
        )
    );

    return tCorr;
}

template<class Type>
tmp<deviceFvMatrix<Type>>
deviceBackwardDdtScheme<Type>::fvmDdt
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

    scalar deltaT = deltaT_();
    scalar deltaT0 = deltaT0_(vf);

    const scalar coefft   = 1 + deltaT/(deltaT + deltaT0);
    const scalar coefft00 = deltaT*deltaT/(deltaT0*(deltaT + deltaT0));
    const scalar coefft0  = coefft + coefft00;

    std::visit
    (
        [
            rDeltaT,
            coefft,
            coefft0,
            coefft00,
            &vf,
            &fvm
        ]
        (const auto& exec)
        {
            exec.template fvmBackInternal<Type>
            (
                rDeltaT,
                coefft,
                coefft0,
                coefft00,
                vf,
                fvm
            );
        },
        exec_
    );

    return tfvm;
}

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

} // End namespace fv

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

} // End namespace Foam


// ************************************************************************* //

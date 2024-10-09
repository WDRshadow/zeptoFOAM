/*---------------------------------------------------------------------------*\
-------------------------------------------------------------------------------
    Copyright (C) 2011-2016 OpenFOAM Foundation
    Copyright (C) 2021 OpenCFD Ltd.
    Copyright (C) 2023-2024 Cineca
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

\*---------------------------------------------------------------------------*/

#include "deviceLimitedSnGrad.H"
#include "deviceGeometricField.H"
#include "deviceLinear.H"
#include "deviceGradScheme.H"

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

#ifdef have_cuda
template<class Type>Foam::fv::deviceLimitedSnGradExecutor Foam::fv::deviceLimitedSnGrad<Type>::exec_ = cudaLimitedSnGradExecutor();
#else
template<class Type>Foam::fv::deviceLimitedSnGradExecutor Foam::fv::deviceLimitedSnGrad<Type>::exec_ = cpuLimitedSnGradExecutor();
#endif

namespace Foam
{

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

namespace fv
{

// * * * * * * * * * * * * * * * Member Functions  * * * * * * * * * * * * * //

template<class Type>
tmp<deviceGeometricField<Type, fvsPatchField, surfaceMesh>>
deviceLimitedSnGrad<Type>::correction
(
    const deviceGeometricField<Type, fvPatchField, volMesh>& vf
) const
{
    const deviceGeometricField<Type, fvsPatchField, surfaceMesh> corr
    (
        correctedScheme_().correction(vf)
    );

    const tmp<deviceGeometricField<Type, fvsPatchField, surfaceMesh>>
        tvfSnGrad = deviceSnGradScheme<Type>::snGrad(vf, deltaCoeffs(vf), "SndGrad");
    const deviceGeometricField<Type, fvsPatchField, surfaceMesh>& vfSnGrad = tvfSnGrad.cref();

    deviceSurfaceScalarField limiter
    (
        "limiter",
        vf.mesh(),
        1.0
    );

    const scalar& limitCoeff = this->limitCoeff_;
    std::visit
    (
        [
            limitCoeff,
            &vfSnGrad,
            &corr,
            &limiter
        ]
        (const auto& exec)
        {
            exec.template computeLimiterExecutor<Type>
            (
                limitCoeff,
                vfSnGrad,
                corr,
                limiter
            );
        },
        exec_
    );

    // if (fv::debug)
    // {
    //     InfoInFunction
    //         << "limiter min: " << min(limiter.primitiveField())
    //         << " max: "<< max(limiter.primitiveField())
    //         << " avg: " << average(limiter.primitiveField()) << endl;


    //     if (fv::debug & 2)
    //     {
    //         static scalar oldTime = -1;
    //         static label subIter = 0;
    //         if (vf.mesh().time().value() != oldTime)
    //         {
    //             oldTime = vf.mesh().time().value();
    //             subIter = 0;
    //         }
    //         else
    //         {
    //             ++subIter;
    //         }
    //         word fieldName("limiter_" + Foam::name(subIter));

    //         GeometricField<scalar, fvPatchField, volMesh> volLimiter
    //         (
    //             IOobject
    //             (
    //                 fieldName,
    //                 vf.mesh().time().timeName(),
    //                 vf.mesh().thisDb(),
    //                 IOobject::NO_READ,
    //                 IOobject::NO_WRITE,
    //                 IOobject::NO_REGISTER
    //             ),
    //             fvc::cellReduce(limiter, minEqOp<scalar>(), scalar(1))
    //         );
    //         Info<< "Writing limiter field to " << volLimiter.objectPath()
    //             << endl;
    //         volLimiter.write();
    //     }
    // }

    return corr*limiter;


}


// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

} // End namespace fv

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

} // End namespace Foam

// * * * * * * * * * * * * * Explicit instantiations  * * * * * * * * * * *  //

// ************************************************************************* //

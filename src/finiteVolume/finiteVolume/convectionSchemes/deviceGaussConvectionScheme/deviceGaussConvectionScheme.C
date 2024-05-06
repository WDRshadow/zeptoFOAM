/*---------------------------------------------------------------------------*\
  =========                 |
  \\      /  F ield         | OpenFOAM: The Open Source CFD Toolbox
   \\    /   O peration     |
    \\  /    A nd           | www.openfoam.com
     \\/     M anipulation  |
-------------------------------------------------------------------------------
    Copyright (C) 2011-2016 OpenFOAM Foundation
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

#include "deviceGaussConvectionScheme.H"
#include "devicefvcSurfaceIntegrate.H"
#include "deviceFvMatrix.H"
#include "kernels.H"

#ifdef have_cuda
template<class Type>Foam::fv::deviceGaussConvectionSchemeExecutor Foam::fv::deviceGaussConvectionScheme<Type>::exec_ = cudaGaussConvectionSchemeExecutor();
#else
template<class Type>Foam::fv::deviceGaussConvectionSchemeExecutor Foam::fv::deviceGaussConvectionScheme<Type>::exec_ = cpuGaussConvectionSchemeExecutor();
#endif

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

namespace Foam
{

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

namespace fv
{

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

template<class Type>
const deviceSurfaceInterpolationScheme<Type>&
deviceGaussConvectionScheme<Type>::interpScheme() const
{
    return tinterpScheme_();
}


template<class Type>
tmp<deviceGeometricField<Type, fvsPatchField, surfaceMesh>>
deviceGaussConvectionScheme<Type>::interpolate
(
    const deviceSurfaceScalarField&,
    const deviceGeometricField<Type, fvPatchField, volMesh>& vf
) const
{
    return tinterpScheme_().interpolate(vf);
}


template<class Type>
tmp<deviceGeometricField<Type, fvsPatchField, surfaceMesh>>
deviceGaussConvectionScheme<Type>::flux
(
    const deviceSurfaceScalarField& faceFlux,
    const deviceGeometricField<Type, fvPatchField, volMesh>& vf
) const
{
    tmp<deviceGeometricField<Type, fvsPatchField, surfaceMesh>> sf
    (
        new deviceGeometricField<Type, fvsPatchField, surfaceMesh>
        (
            "test",
            vf.mesh()
        )
    );
    return sf;

    // return faceFlux*interpolate(faceFlux, vf);
}

template<class Type>
tmp<deviceFvMatrix<Type>>
deviceGaussConvectionScheme<Type>::fvmDiv
(
    const deviceSurfaceScalarField& faceFlux,
    const deviceGeometricField<Type, fvPatchField, volMesh>& vf
) const
{


    tmp<deviceFvMatrix<Type>> tfvm
    (
        new deviceFvMatrix<Type>
        (
            vf
        )
    );
    deviceFvMatrix<Type>& fvm = tfvm.ref();

    tmp<deviceSurfaceScalarField> tweights = tinterpScheme_().weights(vf);
    const deviceSurfaceScalarField& weights = tweights();

    const label nIntFaces =  vf.mesh().nInternalFaces();
    const label numPatches =  vf.mesh().boundaryMesh().size();
    const deviceField<label>& owner = vf.mesh().owner();
    const deviceField<label>& neighbour = vf.mesh().neighbour();

    const deviceField<scalar>& iweights = weights.internalField();
    const deviceField<scalar>& ifaceFlux = faceFlux.internalField();

    deviceField<scalar>& diag = fvm.diag();
    deviceField<scalar>& upper = fvm.upper();
    deviceField<scalar>& lower = fvm.lower();

    std::visit
    (
        [
            nIntFaces,
            &owner,
            &neighbour,
            &iweights,
            &ifaceFlux,
            &diag,
            &upper,
            &lower
        ]
        (const auto& exec)
        {
            exec.fvmGaussDivInternal
            (
                nIntFaces,
                owner,
                neighbour,
                iweights,
                ifaceFlux,
                diag,
                upper,
                lower
            );
        },
        exec_
    );
    // deviceSynchronize();

    for (label patchi = 0; patchi<numPatches; ++patchi)
    {
        const label nPatchFaces = vf.mesh().boundaryMesh()[patchi].size();

        deviceField<Type>& internalCoeffs = fvm.internalCoeffs()[patchi];
        deviceField<Type>& boundaryCoeffs = fvm.boundaryCoeffs()[patchi];
        const deviceField<Type>& bvf = vf.boundaryField()[patchi];
        const deviceField<scalar>& bfaceFlux = faceFlux.boundaryField()[patchi];
        const deviceField<scalar>& bweights = weights.boundaryField()[patchi];

        tmp<deviceField<Type>> tvalueInternalCoeffs = vf.boundaryField()[patchi].valueInternalCoeffs(bweights);
        const deviceField<Type>& valueInternalCoeffs = tvalueInternalCoeffs.cref();
        tmp<deviceField<Type>> tvalueBoundaryCoeffs = vf.boundaryField()[patchi].valueBoundaryCoeffs(bweights);
        const deviceField<Type>& valueBoundaryCoeffs = tvalueBoundaryCoeffs.cref();

        std::visit
        (
            [
                nPatchFaces,
                &owner,
                &bfaceFlux,
                &valueInternalCoeffs,
                &valueBoundaryCoeffs,
                &internalCoeffs,
                &boundaryCoeffs
            ]
            (const auto& exec)
            {
                exec.template fvmGaussDivBoundary<Type>
                (
                    nPatchFaces,
                    owner,
                    bfaceFlux,
                    valueInternalCoeffs,
                    valueBoundaryCoeffs,
                    internalCoeffs,
                    boundaryCoeffs
                );
            },
            exec_
        );

    }
    deviceSynchronize();

    if (tinterpScheme_().corrected())
    {
        NotImplemented;
        // fvm += fvc::surfaceIntegrate(faceFlux*tinterpScheme_().correction(vf));
    }

    return tfvm;
}

/* template<class Type>
tmp<GeometricField<Type, fvPatchField, volMesh>>
gaussConvectionScheme<Type>::fvcDiv
(
    const surfaceScalarField& faceFlux,
    const GeometricField<Type, fvPatchField, volMesh>& vf
) const
{
    tmp<GeometricField<Type, fvPatchField, volMesh>> tConvection
    (
        fvc::surfaceIntegrate(flux(faceFlux, vf))
    );

    tConvection.ref().rename
    (
        "convection(" + faceFlux.name() + ',' + vf.name() + ')'
    );

    return tConvection;
} */


// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

} // End namespace fv

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

} // End namespace Foam

// ************************************************************************* //

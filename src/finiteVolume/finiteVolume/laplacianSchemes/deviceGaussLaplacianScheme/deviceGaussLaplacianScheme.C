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

#include "deviceGaussLaplacianScheme.H"
#include "deviceSurfaceInterpolate.H"
#include "deviceFvMatrix.H"
#include "devicefvcDiv.H"
#include "devicefvcGrad.H"
#include "kernels.H"

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

namespace Foam
{

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

namespace fv
{

#ifdef have_cuda
template<class Type, class GType> deviceGaussLaplacianSchemeExecutor deviceGaussLaplacianScheme<Type, GType>::exec_ = cudaGaussLaplacianSchemeExecutor();
#else
template<class Type, class GType> deviceGaussLaplacianSchemeExecutor deviceGaussLaplacianScheme<Type, GType>::exec_ = cpuGaussLaplacianSchemeExecutor();
#endif

// * * * * * * * * * * * *  Public Member Functions * * * * * * * * * * * *  //

template<class Type, class GType>
tmp<deviceGeometricField<Type, fvsPatchField, surfaceMesh>>
deviceGaussLaplacianScheme<Type, GType>::gammaSnGradCorr
(
    const deviceSurfaceVectorField& SfGammaCorr,
    const deviceGeometricField<Type, fvPatchField, volMesh>& vf
)
{
    tmp<deviceGeometricField<Type, fvsPatchField, surfaceMesh>> tgammaSnGradCorr
    (
        new deviceGeometricField<Type, fvsPatchField, surfaceMesh>
        (
            "gammaSnGradCorr("+vf.name()+')',
            vf.mesh()
        )
    );

    // tgammaSnGradCorr.ref().oriented() = SfGammaCorr.oriented();

    for (direction cmpt = 0; cmpt < pTraits<Type>::nComponents; cmpt++)
    {
        tgammaSnGradCorr.ref().replace
        (
            cmpt,
            devicefvc::dotInterpolate
            (
                SfGammaCorr,
                devicefvc::grad(vf.component(cmpt)).ref()
            )
        );
    }

    return tgammaSnGradCorr;
}


template<class Type, class GType>
tmp<deviceFvMatrix<Type>>
deviceGaussLaplacianScheme<Type, GType>::fvmLaplacian
(
    const deviceGeometricField<GType, fvsPatchField, surfaceMesh>& gamma,
    const deviceGeometricField<Type, fvPatchField, volMesh>&  vf
)
{
    deviceSurfaceScalarField gammaMagSf
    (
        gamma*vf.mesh().magSf()
    );

    tmp<deviceFvMatrix<Type>> tfvm = fvmLaplacianUncorrected
    (
        gammaMagSf,
        this->tsnGradScheme_().deltaCoeffs(vf),
        vf
    );
    deviceFvMatrix<Type>& fvm = tfvm.ref();

    if (this->tsnGradScheme_().corrected())
    {
        if (vf.mesh().openFoamMesh().fluxRequired(vf.name()))
        {
            fvm.faceFluxCorrectionPtr() = new
            deviceGeometricField<Type, fvsPatchField, surfaceMesh>
            (
                this->tsnGradScheme_().correction(vf).ref()*gammaMagSf
            );

            fvm.source() -=
                devicefvc::div
                (
                    *fvm.faceFluxCorrectionPtr()
                )().internalField()*vf.mesh().V();
        }
        else
        {
            fvm.source() -=
                devicefvc::div
                (
                    this->tsnGradScheme_().correction(vf).ref()*gammaMagSf
                )().internalField()*vf.mesh().V();
        }
    }

    return tfvm;
}

template<class Type, class GType>
tmp<deviceFvMatrix<Type>>
deviceGaussLaplacianScheme<Type, GType>::fvmLaplacianUncorrected
(
    const deviceSurfaceScalarField& gammaMagSf,
    const deviceSurfaceScalarField& deltaCoeffs,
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

    const deviceField<label>& owner = vf.mesh().owner();
    const deviceField<label>& neighbour = vf.mesh().neighbour();
    const deviceField<scalar>& gammaMagSfi = gammaMagSf.internalField();
    const deviceField<scalar>& deltaCoeffsi = deltaCoeffs.internalField();

    deviceField<scalar>& diag  = fvm.diag();
    deviceField<scalar>& upper = fvm.upper();

    const label nComps = pTraits<Type>::nComponents;
    const label numPatches = vf.mesh().boundaryMesh().size();
    const label nFaces = vf.mesh().nInternalFaces();

    std::visit
    (
        [
            nFaces,
            &owner,
            &neighbour,
            &gammaMagSfi,
            &deltaCoeffsi,
            &diag,
            &upper
        ]
        (const auto& exec)
        {
            exec.fvmLaplacianUncorrectedInternal
            (
                nFaces,
                owner,
                neighbour,
                gammaMagSfi,
                deltaCoeffsi,
                diag,
                upper
            );
        },
        exec_
    );
    deviceSynchronize();

    for (label patchi = 0; patchi < numPatches; ++patchi)
    {
        const label patchSize = vf.mesh().boundaryMesh()[patchi].size();
        const deviceField<scalar>& gammaMagSfbf = gammaMagSf.boundaryField()[patchi];
        deviceField<Type>& internalCoeffs = fvm.internalCoeffs()[patchi];
        deviceField<Type>& boundaryCoeffs = fvm.boundaryCoeffs()[patchi];

        if (vf.boundaryField()[patchi].coupled())
        {
            // tmp coeffs objects created locally to prevent them going out of scope
            tmp<deviceField<Type>> tgradientInternalCoeffs =
                vf.boundaryField()[patchi].gradientInternalCoeffs(deltaCoeffs.boundaryField()[patchi]);
            const deviceField<Type>& gradientInternalCoeffs = tgradientInternalCoeffs();
            tmp<deviceField<Type>> tgradientBoundaryCoeffs =
                    vf.boundaryField()[patchi].gradientBoundaryCoeffs(deltaCoeffs.boundaryField()[patchi]);
            const deviceField<Type>& gradientBoundaryCoeffs = tgradientBoundaryCoeffs();

            std::visit
            (
                [
                    patchSize,
                    &gammaMagSfbf,
                    &gradientInternalCoeffs,
                    &gradientBoundaryCoeffs,
                    &internalCoeffs,
                    &boundaryCoeffs
                ]
                (const auto& exec)
                {
                    exec.template fvmLaplacianUncorrectedBoundary<Type>
                    (
                        patchSize,
                        gammaMagSfbf,
                        gradientInternalCoeffs,
                        gradientBoundaryCoeffs,
                        internalCoeffs,
                        boundaryCoeffs
                    );
                },
                exec_
            );

        }
        else
        {
            // tmp coeffs objects created locally to prevent them going out of scope
            tmp<deviceField<Type>> tgradientInternalCoeffs = vf.boundaryField()[patchi].gradientInternalCoeffs();
            const deviceField<Type>& gradientInternalCoeffs = tgradientInternalCoeffs();
            tmp<deviceField<Type>> tgradientBoundaryCoeffs = vf.boundaryField()[patchi].gradientBoundaryCoeffs();
            const deviceField<Type>& gradientBoundaryCoeffs = tgradientBoundaryCoeffs();

            std::visit
            (
                [
                    patchSize,
                    &gammaMagSfbf,
                    &gradientInternalCoeffs,
                    &gradientBoundaryCoeffs,
                    &internalCoeffs,
                    &boundaryCoeffs
                ]
                (const auto& exec)
                {
                    exec.template fvmLaplacianUncorrectedBoundary<Type>
                    (
                        patchSize,
                        gammaMagSfbf,
                        gradientInternalCoeffs,
                        gradientBoundaryCoeffs,
                        internalCoeffs,
                        boundaryCoeffs
                    );
                },
                exec_
            );

        }
    }
    deviceSynchronize();

    return tfvm;
}

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

} // End namespace fv

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

} // End namespace Foam


// ************************************************************************* //

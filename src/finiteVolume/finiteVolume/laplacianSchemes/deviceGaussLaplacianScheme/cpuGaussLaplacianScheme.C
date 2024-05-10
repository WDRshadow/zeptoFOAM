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

#include "deviceGaussLaplacianScheme.H"
#include "deviceField.H"

namespace Foam
{

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

namespace fv
{

// * * * * * * * * * * * *  Public Member Functions * * * * * * * * * * * *  //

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

    for(int facei=0; facei < nFaces; ++facei)
    {
        // Compute contribution
        const scalar gammaMagSfDeltaCoeffs = gammaMagSfi[facei]*deltaCoeffsi[facei];

        // Assembly contributions
        upper[facei]           += gammaMagSfDeltaCoeffs;
        diag[owner[facei]]     -= gammaMagSfDeltaCoeffs;
        diag[neighbour[facei]] -= gammaMagSfDeltaCoeffs;
    }

    for (label patchi = 0; patchi < numPatches; ++patchi)
    {
        const label patchSize = vf.mesh().boundaryMesh()[patchi].size();
        const deviceField<scalar>& gammaMagSfbf = gammaMagSf.boundaryField()[patchi];
        deviceField<Type>& internalCoeffs = fvm.internalCoeffs()[patchi];
        deviceField<Type>& boundaryCoeffs = fvm.boundaryCoeffs()[patchi];
        bool sync = ((patchi + 1) == numPatches);

        if (vf.boundaryField()[patchi].coupled())
        {
            // tmp coeffs objects created locally to prevent them going out of scope
            tmp<deviceField<Type>> tgradientInternalCoeffs =
                vf.boundaryField()[patchi].gradientInternalCoeffs(deltaCoeffs.boundaryField()[patchi]);
            const deviceField<Type>& gradientInternalCoeffs = tgradientInternalCoeffs();
            tmp<deviceField<Type>> tgradientBoundaryCoeffs =
                    vf.boundaryField()[patchi].gradientBoundaryCoeffs(deltaCoeffs.boundaryField()[patchi]);
            const deviceField<Type>& gradientBoundaryCoeffs = tgradientBoundaryCoeffs();

            for(int facei = 0; facei < patchSize; ++facei)
            {
                internalCoeffs[facei] += gammaMagSfbf[facei]*gradientInternalCoeffs[facei];
                boundaryCoeffs[facei] -= gammaMagSfbf[facei]*gradientBoundaryCoeffs[facei];
            }
        }
        else
        {
            // tmp coeffs objects created locally to prevent them going out of scope
            tmp<deviceField<Type>> tgradientInternalCoeffs = vf.boundaryField()[patchi].gradientInternalCoeffs();
            const deviceField<Type>& gradientInternalCoeffs = tgradientInternalCoeffs();
            tmp<deviceField<Type>> tgradientBoundaryCoeffs = vf.boundaryField()[patchi].gradientBoundaryCoeffs();
            const deviceField<Type>& gradientBoundaryCoeffs = tgradientBoundaryCoeffs();

            for(int facei = 0; facei < patchSize; ++facei)
            {
                internalCoeffs[facei] += gammaMagSfbf[facei]*gradientInternalCoeffs[facei];
                boundaryCoeffs[facei] -= gammaMagSfbf[facei]*gradientBoundaryCoeffs[facei];
            }
        }
    }

    return tfvm;
}
// * * * * * * * * * * * *  Explicit instantiations * * * * * * * * * * * *  //

#define makefvmLaplacianUncorrected(Type)                         \
template tmp<deviceFvMatrix<Type>>                                \
deviceGaussLaplacianScheme<Type, scalar>::fvmLaplacianUncorrected \
(                                                                 \
    const deviceSurfaceScalarField& gamma,                        \
    const deviceSurfaceScalarField& deltaCoeffs,                  \
    const deviceGeometricField<Type, fvPatchField, volMesh>&  vf  \
);

makefvmLaplacianUncorrected(scalar)
makefvmLaplacianUncorrected(vector)

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

} // End namespace fv

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

} // End namespace Foam

// * * * * * * * * * * * *  Explicit instantiations * * * * * * * * * * * *  //

// ************************************************************************* //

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
#include "kernels.H"
#include "cpuField.H"

namespace Foam
{

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

namespace fv
{

// * * * * * * * * * * * *  Public Member Functions * * * * * * * * * * * *  //

template<template<class> class deviceField, class Type, class GType>
tmp<deviceFvMatrix<deviceField, Type>>
deviceGaussLaplacianScheme<deviceField, Type, GType>::fvmLaplacianUncorrected
(
    const deviceSurfaceField<deviceField, GType>& gamma,
    const deviceSurfaceField<deviceField, GType>& deltaCoeffs,
    const deviceVolumeField<deviceField, Type>&  vf
)
{
    tmp<deviceFvMatrix<deviceField, Type>> tfvm
    (
        new deviceFvMatrix<deviceField, Type>
        (
            vf
        )
    );
    deviceFvMatrix<deviceField, Type>& fvm = tfvm.ref();

    const int* owners = vf.mesh().owner().cdata();
    const int* neighs = vf.mesh().neighbour().cdata();
    const double* gammaPtr = gamma.internalField().cdata();
    const double* faceAreas = vf.mesh().magSf().internalField().cdata();
    const double* deltaCoeffsPtr = deltaCoeffs.internalField().cdata();
    double* diag = fvm.diag().data();
    double* upper = fvm.upper().data();
    //double* source = reinterpret_cast<double*>(fvm.source().data());
    const label nComps = pTraits<Type>::nComponents;
    const label numPatches = vf.mesh().boundaryMesh().size();

    for(int facei=0; facei < vf.mesh().nInternalFaces(); ++facei)
    {
        // Get the indices of the previous and the next cell
        int own = owners[facei];
        int nei = neighs[facei];

        // Compute contribution
        double gammaMagSfDeltaCoeffs = gammaPtr[facei]*faceAreas[facei]*deltaCoeffsPtr[facei];

        // Assembly contributions
        upper[facei] += gammaMagSfDeltaCoeffs;
        diag[own]    -= gammaMagSfDeltaCoeffs;
        diag[nei]    -= gammaMagSfDeltaCoeffs;
    }

    for (label patchi = 0; patchi<numPatches; ++patchi)
    {
        const int beginFace = vf.mesh().boundaryMesh()[patchi].begin();
        const int endFace = vf.mesh().boundaryMesh()[patchi].end();
        const double* pGammaPtr = gamma.boundaryField()[patchi].cdata();
        double* internalCoeffs = reinterpret_cast<double*>(fvm.internalCoeffs()[patchi].data());
        double* boundaryCoeffs = reinterpret_cast<double*>(fvm.boundaryCoeffs()[patchi].data());
        const double* faceAreas = vf.mesh().magSf().boundaryField()[patchi].cdata();
        if (vf.boundaryField()[patchi].coupled())
        {

            // tmp coeffs objects created locally to prevent them going out of scope
            tmp<deviceField<Type>> gradientInternalCoeffsTmp =
                vf.boundaryField()[patchi].gradientInternalCoeffs(deltaCoeffs.boundaryField()[patchi]);
            const double* gradientInternalCoeffs = reinterpret_cast<const double*>(gradientInternalCoeffsTmp.cref().cdata());
            tmp<deviceField<Type>> gradientBoundaryCoeffsTmp =
                    vf.boundaryField()[patchi].gradientBoundaryCoeffs(deltaCoeffs.boundaryField()[patchi]);
            const double* gradientBoundaryCoeffs = reinterpret_cast<const double*>(gradientBoundaryCoeffsTmp.cref().cdata());


            for(int facei=beginFace; facei<endFace; ++facei)
            {
                // Extract indices
                int own = owners[facei];
                int iLocFace = facei - beginFace;

                double gammaMagSf = pGammaPtr[iLocFace]*faceAreas[iLocFace];

                for(int cmpt=0; cmpt < nComps; ++cmpt)
                {
                    internalCoeffs[cmpt + iLocFace*nComps] += gammaMagSf*gradientInternalCoeffs[cmpt + iLocFace*nComps];
                    boundaryCoeffs[cmpt + iLocFace*nComps] -= gammaMagSf*gradientBoundaryCoeffs[cmpt + iLocFace*nComps];
                }
            }

        }
        else
        {
            // tmp coeffs objects created locally to prevent them going out of scope
            tmp<deviceField<Type>> gradientInternalCoeffsTmp = vf.boundaryField()[patchi].gradientInternalCoeffs();
            const double* gradientInternalCoeffs = reinterpret_cast<const double*>(gradientInternalCoeffsTmp.cref().cdata());
            tmp<deviceField<Type>> gradientBoundaryCoeffsTmp = vf.boundaryField()[patchi].gradientBoundaryCoeffs();
            const double* gradientBoundaryCoeffs = reinterpret_cast<const double*>(gradientBoundaryCoeffsTmp.cref().cdata());


            for(int facei=beginFace; facei<endFace; ++facei)
            {
                // Extract indices
                int own = owners[facei];
                int iLocFace = facei - beginFace;

                double gammaMagSf = pGammaPtr[iLocFace]*faceAreas[iLocFace];

                for(int cmpt=0; cmpt < nComps; ++cmpt)
                {
                    internalCoeffs[cmpt + iLocFace*nComps] += gammaMagSf*gradientInternalCoeffs[cmpt + iLocFace*nComps];
                    boundaryCoeffs[cmpt + iLocFace*nComps] -= gammaMagSf*gradientBoundaryCoeffs[cmpt + iLocFace*nComps];
                }

            }
        }
    }

    return tfvm;
}
// * * * * * * * * * * * *  Explicit instantiations * * * * * * * * * * * *  //

#define makefvmLaplacianUncorrected(Type)                                   \
template tmp<deviceFvMatrix<cpuField, Type>>                                \
deviceGaussLaplacianScheme<cpuField, Type, scalar>::fvmLaplacianUncorrected \
(                                                                           \
    const deviceSurfaceField<cpuField, scalar>& gamma,                      \
    const deviceSurfaceField<cpuField, scalar>& deltaCoeffs,                \
    const deviceVolumeField<cpuField, Type>&  vf                            \
);

makefvmLaplacianUncorrected(scalar)
makefvmLaplacianUncorrected(vector)

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

} // End namespace fv

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

} // End namespace Foam

// * * * * * * * * * * * *  Explicit instantiations * * * * * * * * * * * *  //

// ************************************************************************* //

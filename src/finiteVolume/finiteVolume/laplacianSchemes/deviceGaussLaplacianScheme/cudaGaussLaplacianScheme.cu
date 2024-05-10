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
#include "kernels.H"
#include "global.cuh"

// * * * * * * * * * * * * * * * * CUDA Kernels  * * * * * * * * * * * * * * //

__global__
void cudaFvmLaplacianUncorrectedInternal
(
    const int            nInternalFaces,
    const int *    const owners,
    const int *    const neighs,
    const double * const gamma,
    const double * const deltaCoeffs,
          double * const diag,
          double * const upper
)
{
    int facei = blockIdx.x * blockDim.x + threadIdx.x;
    if (facei < nInternalFaces)
    {
        // Get the indices of the previous and the next cell
        int own = owners[facei];
        int nei = neighs[facei];

        // Compute contribution
        double gammaMagSfDeltaCoeffs = gamma[facei]*deltaCoeffs[facei];

        // Assembly contributions
        upper[facei] += gammaMagSfDeltaCoeffs;
        atomicAdd(&diag[own], -gammaMagSfDeltaCoeffs);
        atomicAdd(&diag[nei], -gammaMagSfDeltaCoeffs);
    }

    return;
}

template <int nComps>
__global__
void cudaFvmLaplacianUncorrectedBoundary
(
    const int            size,
    const double * const gamma,
    const double * const gradientInternalCoeffs,
    const double * const gradientBoundaryCoeffs,
          double * const internalCoeffs,
          double * const boundaryCoeffs
)
{
    int facei = blockIdx.x * blockDim.x + threadIdx.x;
    if (facei < size)
    {
        double gammaMagSf = gamma[facei];

        for(int cmpt=0; cmpt < nComps; ++cmpt)
        {
            internalCoeffs[cmpt + facei*nComps] +=  gammaMagSf*gradientInternalCoeffs[cmpt + facei*nComps];
            boundaryCoeffs[cmpt + facei*nComps] += -gammaMagSf*gradientBoundaryCoeffs[cmpt + facei*nComps];
        }
    }

    return;
}

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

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
    const deviceGeometricField<Type, fvPatchField, volMesh>&  vf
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

    int numBlocks = (nFaces + NUM_THREADS_PER_BLOCK - 1) / NUM_THREADS_PER_BLOCK;
    cudaFvmLaplacianUncorrectedInternal<<<numBlocks, NUM_THREADS_PER_BLOCK>>>
    (
        nFaces,
        owner.cdata(),
        neighbour.cdata(),
        gammaMagSfi.cdata(),
        deltaCoeffsi.cdata(),
        diag.data(),
        upper.data()
    );
    CHECK_LAST_CUDA_ERROR();
    deviceSynchronize();


    for (label patchi = 0; patchi<numPatches; ++patchi)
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

            if (patchSize)
            {
                const label nComps = pTraits<Type>::nComponents;
                int numBlocks = (patchSize + NUM_THREADS_PER_BLOCK - 1) / NUM_THREADS_PER_BLOCK;
                cudaFvmLaplacianUncorrectedBoundary<nComps><<<numBlocks, NUM_THREADS_PER_BLOCK>>>
                (
                    patchSize,
                    gammaMagSfbf.cdata(),
                    reinterpret_cast<const double*>(gradientInternalCoeffs.cdata()),
                    reinterpret_cast<const double*>(gradientBoundaryCoeffs.cdata()),
                    reinterpret_cast<double*>(internalCoeffs.data()),
                    reinterpret_cast<double*>(boundaryCoeffs.data())
                );
                CHECK_LAST_CUDA_ERROR();
                if (sync)
                    deviceSynchronize();
            }
        }
        else
        {
            // tmp coeffs objects created locally to prevent them going out of scope
            tmp<deviceField<Type>> tgradientInternalCoeffs = vf.boundaryField()[patchi].gradientInternalCoeffs();
            const deviceField<Type>& gradientInternalCoeffs = tgradientInternalCoeffs();
            tmp<deviceField<Type>> tgradientBoundaryCoeffs = vf.boundaryField()[patchi].gradientBoundaryCoeffs();
            const deviceField<Type>& gradientBoundaryCoeffs = tgradientBoundaryCoeffs();

            if (patchSize)
            {
                const label nComps = pTraits<Type>::nComponents;
                int numBlocks = (patchSize + NUM_THREADS_PER_BLOCK - 1) / NUM_THREADS_PER_BLOCK;
                cudaFvmLaplacianUncorrectedBoundary<nComps><<<numBlocks, NUM_THREADS_PER_BLOCK>>>
                (
                    patchSize,
                    gammaMagSfbf.cdata(),
                    reinterpret_cast<const double*>(gradientInternalCoeffs.cdata()),
                    reinterpret_cast<const double*>(gradientBoundaryCoeffs.cdata()),
                    reinterpret_cast<double*>(internalCoeffs.data()),
                    reinterpret_cast<double*>(boundaryCoeffs.data())
                );
                CHECK_LAST_CUDA_ERROR();
                if (sync)
                    deviceSynchronize();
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

// ************************************************************************* //

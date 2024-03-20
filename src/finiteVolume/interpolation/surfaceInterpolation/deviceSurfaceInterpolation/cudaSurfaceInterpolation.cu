/*---------------------------------------------------------------------------*\
  =========                 |
  \\      /  F ield         | OpenFOAM: The Open Source CFD Toolbox
   \\    /   O peration     |
    \\  /    A nd           | www.openfoam.com
     \\/     M anipulation  |
-------------------------------------------------------------------------------
    Copyright (C) 2011-2016 OpenFOAM Foundation
    Copyright (C) 2017-2022 OpenCFD Ltd.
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


// ************************************************************************* //

#include "deviceSurfaceInterpolation.H"
#include "deviceMesh.H"
#include "deviceVolumeField.H"
#include "deviceSurfaceField.H"
#include "deviceField.H"
#include "kernels.H"
#include "global.cuh"

// * * * * * * * * * * * * * * * * CUDA Kernels  * * * * * * * * * * * * * * //

__global__
void cudaComputeWeightsInternal
(
    const int            nInternalFaces,
    const int    * const owner,
    const int    * const neighbour,
    const double * const C,
    const double * const Cf,
    const double * const Sf,
          double * const w
)
{
    int facei = blockIdx.x * blockDim.x + threadIdx.x;
    if (facei < nInternalFaces)
    {
        // Extract indices
        int own = owner[facei];
        int nei = neighbour[facei];

        double SfdOwn  = Sf[3*facei + 0] * (Cf[3*facei + 0] - C[3*own + 0]);
               SfdOwn += Sf[3*facei + 1] * (Cf[3*facei + 1] - C[3*own + 1]);
               SfdOwn += Sf[3*facei + 2] * (Cf[3*facei + 2] - C[3*own + 2]);
        double SfdNei  = Sf[3*facei + 0] * (C[3*nei + 0] - Cf[3*facei + 0]);
               SfdNei += Sf[3*facei + 1] * (C[3*nei + 1] - Cf[3*facei + 1]);
               SfdNei += Sf[3*facei + 2] * (C[3*nei + 2] - Cf[3*facei + 2]);
        SfdOwn = fabs(SfdOwn);
        SfdNei = fabs(SfdNei);
        if (fabs(SfdOwn + SfdNei) > 1.0e-12)
        {
            w[facei] = SfdNei/(SfdOwn + SfdNei);
        }
        else
        {
            w[facei] = 0.5;
        }
    }
    return;
}

__global__
void cudaComputeDeltaCoeffsInternal
(
    const int            nInternalFaces,
    const double * const ccDists,
          double * const deltaCoeffs
)
{
    // Computation
    int facei = blockIdx.x * blockDim.x + threadIdx.x;
    if (facei < nInternalFaces)
    {
        deltaCoeffs[facei] = 1.0/ccDists[facei];
    }
    return;
}

__global__
void cudaComputeDeltaCoeffsBoundary
(
    const int            beginFace,
    const int            endFace,
    const double * const cfDists,
          double * const deltaCoeffs
)
{
    // Computation
    int iLocFace = blockIdx.x * blockDim.x + threadIdx.x;
    int facei = beginFace + iLocFace;
    if (facei < endFace)
    {
        deltaCoeffs[iLocFace] = 1.0/cfDists[facei];
    }
    return;
}

__global__
void cudaComputeNonOrthoDeltaCoeffsInternal
(
    const int            nInternalFaces,
    const int *          owners,
    const int *          neighs,
    const double * const C,
    const double * const Sf,
    const double * const magSf,
          double * const nonOrthoDeltaCoeffs
)
{
    // Computation
    int iFace = blockIdx.x * blockDim.x + threadIdx.x;
    if (iFace < nInternalFaces)
    {
        // Extract indices
        int iOwner = owners[iFace];
        int iNeighs = neighs[iFace];

        double delta;
        double magDelta = 0;
        double unitSf;
        double unitSfDelta = 0;

        for(int i=0; i<3; ++i)
        {
            delta = C[iNeighs*3+i] - C[iOwner*3+i];
            magDelta += delta * delta;
            unitSf = Sf[iFace*3+i]/magSf[iFace];
            unitSfDelta += delta * unitSf;
        }

        magDelta = sqrt(magDelta);
        nonOrthoDeltaCoeffs[iFace] = 1.0 / fmax(unitSfDelta, 0.05*magDelta);
    }
    return;
}

__global__
void cudaComputeNonOrthoDeltaCoeffsBoundary
(
    const int            beginFace,
    const int            endFace,
    const int *          owners,
    const double * const C,
    const double * const Cf,
    const double * const Sf,
    const double * const magSf,
          double * const nonOrthoDeltaCoeffs
)
{
    // Computation
    int iLocFace = blockIdx.x * blockDim.x + threadIdx.x;
    int iFace = beginFace + iLocFace;
    if (iFace < endFace)
    {
        int iOwner = owners[iFace];

        double delta;
        double magDelta = 0;
        double unitSf;
        double unitSfDelta = 0;

        for(int i=0; i<3; ++i)
        {
            delta = Cf[iFace*3+i] - C[iOwner*3+i];
            magDelta += delta * delta;
            unitSf = Sf[iLocFace*3+i]/magSf[iFace];
            unitSfDelta += delta * unitSf;
        }

        magDelta = sqrt(magDelta);
        nonOrthoDeltaCoeffs[iLocFace] = 1.0 / fmax(unitSfDelta, 0.05*magDelta);
    }
    return;
}

__global__
void cudaNonOrthCorrectionVectors
(
    const int nInternalFaces,
    const double * const C,
    const int * const owner,
    const int * const neighbour,
    const double * const Sf,
    const double * const magSf,
    const double * const NonOrthoDeltaCoeffs,
    double * const corrVecs
)
{
    int facei = blockIdx.x * blockDim.x + threadIdx.x;
    if (facei < nInternalFaces)
    {
        double invMagSf = 1.0 / magSf[facei];
        int own = owner[facei];
        int nei = neighbour[facei];
        for (int cmpt = 0; cmpt < 3; ++cmpt)
        {
            corrVecs[3*facei+cmpt] = Sf[3*facei+cmpt]*invMagSf
                                    - (C[3*nei+cmpt] - C[3*own+cmpt])
                                    *NonOrthoDeltaCoeffs[facei];
        }
    }
    return;
}

// * * * * * * * * * * * * * * * Member Functions  * * * * * * * * * * * * * //

template <template<class> class deviceField>
const Foam::deviceSurfaceField<deviceField, Foam::scalar>& Foam::deviceSurfaceInterpolation<deviceField>::weights() const
{
    if (!weights_)
    {
        surfaceScalarField weightsOr(this->mesh_.openFoamMesh().weights());
        this->weights_.reset
        (
            new deviceSurfaceField<deviceField, Foam::scalar>
            (
                "weights",
                this->mesh_,
                weightsOr
            )
        );
        //this->weights_.reset
        //(
        //    new deviceSurfaceField<deviceField, Foam::scalar>
        //    (
        //        "weights",
        //        this->mesh_
        //    )
        //);
        //int numBlocks = (this->mesh_.nInternalFaces() + NUM_THREADS_PER_BLOCK - 1) / NUM_THREADS_PER_BLOCK;
        //cudaComputeWeightsInternal<<<numBlocks, NUM_THREADS_PER_BLOCK>>>
        //(
        //        this->mesh_.nInternalFaces(),
        //        this->mesh_.owner().cdata(),
        //        this->mesh_.neighbour().cdata(),
        //        reinterpret_cast<const double*>(this->mesh_.C().internalField().cdata()),
        //        reinterpret_cast<const double*>(this->mesh_.Cf().internalField().cdata()),
        //        reinterpret_cast<const double*>(this->mesh_.Sf().internalField().cdata()),
        //        this->weights_.ref().internalField().data()
        //);
        //CHECK_LAST_CUDA_ERROR();

        //label numPatches = this->mesh_.boundaryMesh().size();
        //for (label patchi = 0; patchi<numPatches; ++patchi)
        //{
        //    scalar one(1.0);
        //    this->weights_.ref().boundaryField()[patchi] = one;
        //}
        //deviceSynchronize();
    }

    return weights_();
}

template <template<class> class deviceField>
const Foam::deviceSurfaceField<deviceField, Foam::scalar>& Foam::deviceSurfaceInterpolation<deviceField>::deltaCoeffs() const
{
    if (!deltaCoeffs_)
    {
        surfaceScalarField deltaC(this->mesh_.openFoamMesh().deltaCoeffs());
        this->deltaCoeffs_.reset
        (
            new deviceSurfaceField<deviceField, Foam::scalar>
            (
                "deltaCoeffs",
                this->mesh_,
                deltaC
            )
        );

        //this->deltaCoeffs_.reset
        //(
        //    new deviceSurfaceField<deviceField, Foam::scalar>
        //    (
        //        "deltaCoeffs",
        //        this->mesh_
        //    )
        //);
        //int numBlocks = (this->mesh_.nInternalFaces() + NUM_THREADS_PER_BLOCK - 1) / NUM_THREADS_PER_BLOCK;
        //cudaComputeDeltaCoeffsInternal<<<numBlocks, NUM_THREADS_PER_BLOCK>>>
        //(
        //    this->mesh_.nInternalFaces(),
        //    this->mesh_.cellCentreDist().cdata(),
        //    this->deltaCoeffs_.ref().internalField().data()
        //);
        //CHECK_LAST_CUDA_ERROR();

        //label numPatches = this->mesh_.boundaryMesh().size();
        //for (label patchi = 0; patchi < numPatches; ++patchi)
        //{
        //    const int beginFace = this->mesh_.boundaryMesh()[patchi].begin();
        //    const int endFace = this->mesh_.boundaryMesh()[patchi].end();
        //    int numBlocks = (endFace - beginFace + NUM_THREADS_PER_BLOCK) / NUM_THREADS_PER_BLOCK;
        //    cudaComputeDeltaCoeffsBoundary<<<numBlocks, NUM_THREADS_PER_BLOCK>>>
        //    (
        //        beginFace,
        //        endFace,
        //        this->mesh_.ownerFaceDist().boundaryField()[patchi].cdata(),
        //        this->deltaCoeffs_.ref().boundaryField()[patchi].data()
        //    );
        //    CHECK_LAST_CUDA_ERROR();
        //}
        //deviceSynchronize();
    }

    return deltaCoeffs_();
}

template <template<class> class deviceField>
const Foam::deviceSurfaceField<deviceField, Foam::scalar>& Foam::deviceSurfaceInterpolation<deviceField>::nonOrthoDeltaCoeffs() const
{
    if (!nonOrthoDeltaCoeffs_)
    {
        surfaceScalarField noDeltaC(this->mesh_.openFoamMesh().nonOrthDeltaCoeffs());
        this->nonOrthoDeltaCoeffs_.reset
        (
            new deviceSurfaceField<deviceField, Foam::scalar>
            (
                "nonOrthoDeltaCoeffs",
                this->mesh_,
                noDeltaC
            )
        );
        //this->nonOrthoDeltaCoeffs_.reset
        //(
        //    new deviceSurfaceField<deviceField, Foam::scalar>
        //    (
        //        "nonOrthoDeltaCoeffs",
        //        this->mesh_
        //    )
        //);

        //int numBlocks = (this->mesh_.nInternalFaces() + NUM_THREADS_PER_BLOCK - 1) / NUM_THREADS_PER_BLOCK;
        //cudaComputeNonOrthoDeltaCoeffsInternal<<<numBlocks, NUM_THREADS_PER_BLOCK>>>
        //(
        //    this->mesh_.nInternalFaces(),
        //    this->mesh_.owner().cdata(),
        //    this->mesh_.neighbour().cdata(),
        //    reinterpret_cast<const double *>(this->mesh_.C().internalField().cdata()),
        //    reinterpret_cast<const double *>(this->mesh_.Sf().internalField().cdata()),
        //    this->mesh_.magSf().internalField().cdata(),
        //    this->nonOrthoDeltaCoeffs_.ref().internalField().data()
        //);
        //CHECK_LAST_CUDA_ERROR();

        //label numPatches = this->mesh_.boundaryMesh().size();
        //for (label patchi = 0; patchi < numPatches; ++patchi)
        //{
        //    const int beginFace = this->mesh_.boundaryMesh()[patchi].begin();
        //    const int endFace = this->mesh_.boundaryMesh()[patchi].end();
        //    int numBlocks       = (endFace - beginFace + NUM_THREADS_PER_BLOCK) / NUM_THREADS_PER_BLOCK;
        //    cudaComputeNonOrthoDeltaCoeffsBoundary<<<numBlocks, NUM_THREADS_PER_BLOCK>>>
        //    (
        //        beginFace,
        //        endFace,
        //        this->mesh_.owner().cdata(),
        //        reinterpret_cast<const double *>(this->mesh_.C().internalField().cdata()),
        //        reinterpret_cast<const double *>(this->mesh_.Cf().boundaryField()[patchi].cdata()),
        //        reinterpret_cast<const double *>(this->mesh_.Sf().boundaryField()[patchi].cdata()),
        //        this->mesh_.magSf().boundaryField()[patchi].cdata(),
        //        this->nonOrthoDeltaCoeffs_.ref().boundaryField()[patchi].data()
        //    );
        //    CHECK_LAST_CUDA_ERROR();
        //}
        //deviceSynchronize();

    }
    return nonOrthoDeltaCoeffs_();
}

template <template<class> class deviceField>
const Foam::deviceSurfaceField<deviceField, Foam::vector>&
Foam::deviceSurfaceInterpolation<deviceField>::nonOrthCorrectionVectors() const
{
    if (!nonOrthCorrectionVectors_)
    {
        surfaceVectorField noCorrV(this->mesh_.openFoamMesh().nonOrthCorrectionVectors());
        this->nonOrthCorrectionVectors_.reset
        (
            new deviceSurfaceField<deviceField, Foam::vector>
            (
                "nonOrthCorrectionVectors",
                this->mesh_,
                noCorrV
            )
        );
        //this->nonOrthCorrectionVectors_.reset
        //(
        //    new deviceSurfaceField<deviceField, Foam::vector>
        //    (
        //        "nonOrthoDeltaCoeffs",
        //        this->mesh_
        //    )
        //);

//        auto& corrVecs = nonOrthCorrectionVectors_().internalField();
//        // corrVecs.setOriented();
//        tmp<deviceSurfaceField<deviceField, Foam::scalar>> tNonOrthoDeltaCoeffs(this->nonOrthoDeltaCoeffs());
//        // const deviceField<Foam::scalar>& NonOrthoDeltaCoeffs = tNonOrthoDeltaCoeffs().internalField();
//
//        // Set local references to mesh data
//        const deviceField<vector>& C = this->mesh_.C().internalField();
//        const deviceField<label>& owner = this->mesh_.owner();
//        const deviceField<label>& neighbour = this->mesh_.neighbour();
//        const deviceField<vector>& Sf = this->mesh_.Sf().internalField();
//        const deviceField<scalar>& magSf = this->mesh_.magSf().internalField();
//
//        // Kernel computing internal field
//        int numBlocks = (this->mesh_.nInternalFaces() + NUM_THREADS_PER_BLOCK - 1) / NUM_THREADS_PER_BLOCK;
//        cudaNonOrthCorrectionVectors<<<numBlocks, NUM_THREADS_PER_BLOCK>>>
//        (
//            this->mesh_.nInternalFaces(),
//            reinterpret_cast<const double *>(this->mesh_.C().internalField().cdata()),
//            this->mesh_.owner().cdata(),
//            this->mesh_.neighbour().cdata(),
//            reinterpret_cast<const double *>(this->mesh_.Sf().internalField().cdata()),
//            this->mesh_.magSf().internalField().cdata(),
//            tNonOrthoDeltaCoeffs().internalField().cdata(),
//            reinterpret_cast<double *>(corrVecs.data())
//        );
//        CHECK_LAST_CUDA_ERROR();
//        deviceSynchronize();
//
//        // Boundary correction vectors set to zero for boundary patches
//        // and calculated consistently with internal corrections for
//        // coupled patches
//        auto& corrVecsBf = nonOrthCorrectionVectors_().boundaryField();

        //label numPatches = this->mesh_.boundaryMesh().size();
        //for (label patchi = 0; patchi < numPatches; ++patchi)
        //{
        //    devicePatchField<deviceField, vector>& patchCorrVecs = corrVecsBf[patchi];

        //    const devicePatch& p = patchCorrVecs.patch();

        //    if (!patchCorrVecs.coupled())
        //    {
        //        patchCorrVecs = Zero;
        //    }
        //    else
        //    {
        //        // TODO: coupled patches implementation
        //        patchCorrVecs = Zero;
        //        NotImplemented;
        //    }

        //    // Optionally correct
        //    p.makeNonOrthoCorrVectors<deviceField>(patchCorrVecs);
        //}
    }

    return nonOrthCorrectionVectors_();
}

// * * * * * * * * * * * * * Explicit instantiations  * * * * * * * * * * * //

template const Foam::deviceSurfaceField<Foam::cudaField, Foam::scalar>& Foam::deviceSurfaceInterpolation<Foam::cudaField>::weights() const;
template const Foam::deviceSurfaceField<Foam::cudaField, Foam::scalar>& Foam::deviceSurfaceInterpolation<Foam::cudaField>::deltaCoeffs() const;
template const Foam::deviceSurfaceField<Foam::cudaField, Foam::scalar>& Foam::deviceSurfaceInterpolation<Foam::cudaField>::nonOrthoDeltaCoeffs() const;
template const Foam::deviceSurfaceField<Foam::cudaField, Foam::vector>& Foam::deviceSurfaceInterpolation<Foam::cudaField>::nonOrthCorrectionVectors() const;

// ************************************************************************* //

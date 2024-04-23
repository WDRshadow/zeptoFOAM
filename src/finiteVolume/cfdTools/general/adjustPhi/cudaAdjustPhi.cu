/*---------------------------------------------------------------------------*\
  =========                 |
  \\      /  F ield         | OpenFOAM: The Open Source CFD Toolbox
   \\    /   O peration     |
    \\  /    A nd           | www.openfoam.com
     \\/     M anipulation  |
-------------------------------------------------------------------------------
    Copyright (C) 2011-2016 OpenFOAM Foundation
    Copyright (C) 2019 OpenCFD Ltd.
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

#include "deviceAdjustPhi.H"
#include "global.cuh"
#include "kernels.H"
// #include "inletOutletFvPatchFields.H"

// * * * * * * * * * * * * * * * * CUDA Kernels  * * * * * * * * * * * * * * //

__global__
void cudaMassInOut
(
    const int nPatchFaces,
    const double * const phiPtr,
    double * const massIn,
    double * const massOut
)
{
    __shared__ double massInTemp[NUM_THREADS_PER_BLOCK];
    __shared__ double massOutTemp[NUM_THREADS_PER_BLOCK];
    int facei    = blockIdx.x * blockDim.x + threadIdx.x;
    int faceiLoc = threadIdx.x;
    massInTemp[faceiLoc] = 0.0;
    massOutTemp[faceiLoc] = 0.0;
    if (facei < nPatchFaces)
    {
        if (phiPtr[facei] < 0.0)
        {
            massInTemp[faceiLoc] -= phiPtr[facei];
        }
        else
        {
            massOutTemp[faceiLoc] += phiPtr[facei];
        }
        __syncthreads();

        if (faceiLoc == 0)
        {
            double massInSum = 0;
            double massOutSum = 0;
            for (int iThread = 0; iThread < NUM_THREADS_PER_BLOCK; ++iThread)
            {
                massInSum += massInTemp[iThread];
                massOutSum += massOutTemp[iThread];
            }
            atomicAdd(massIn, massInSum);
            atomicAdd(massOut, massOutSum);
        }
    }
}

__global__
void cudaAdjustPhi
(
    const int nPatchFaces,
    const double massCorr,
    double * const phiPtr
)
{
    int facei    = blockIdx.x * blockDim.x + threadIdx.x;
    if (facei < nPatchFaces)
    {
        phiPtr[facei] *= massCorr;
    }
}

// * * * * * * * * * * * * * * * Global Functions  * * * * * * * * * * * * * //

bool Foam::adjustPhi
(
    deviceSurfaceField<scalar>& phi,
    const deviceVolumeField<vector>& U,
    deviceVolumeField<scalar>& p
)
{
    if (p.needReference())
    {
        deviceField<scalar> massInFld(1, 0.0);
        deviceField<scalar> fixedMassOutFld(1, 0.0);
        deviceField<scalar> adjustableMassOutFld(1, 0.0);
        scalar* massInPtr = massInFld.data();
        scalar* fixedMassOutPtr = fixedMassOutFld.data();
        scalar* adjustableMassOutPtr = adjustableMassOutFld.data();
        scalar massIn;
        scalar fixedMassOut;
        scalar adjustableMassOut;

        label numPatches = phi.boundaryField().numPatches();
        for (label patchi=0; patchi<numPatches; ++patchi)
        {
            if (!phi.boundaryField()[patchi].coupled())
            {
                if (U.boundaryField()[patchi].fixesValue() && true /*&& !isA<inletOutletFvPatchVectorField>(Up)*/)
                {
                    scalar* phiPtr = phi.boundaryField()[patchi].data();
                    const label nPatchFaces = phi.boundaryField()[patchi].size();
                    const label numBlocks = (nPatchFaces + NUM_THREADS_PER_BLOCK - 1) / NUM_THREADS_PER_BLOCK;
                    if (numBlocks)
                    {
                        cudaMassInOut<<<numBlocks, NUM_THREADS_PER_BLOCK>>>
                        (
                            nPatchFaces,
                            phiPtr,
                            massInPtr,
                            fixedMassOutPtr
                        );
                    }
                }
                else
                {
                    scalar* phiPtr = phi.boundaryField()[patchi].data();
                    const label nPatchFaces = phi.boundaryField()[patchi].size();
                    const label numBlocks = (nPatchFaces + NUM_THREADS_PER_BLOCK - 1) / NUM_THREADS_PER_BLOCK;
                    if (numBlocks)
                    {
                        cudaMassInOut<<<numBlocks, NUM_THREADS_PER_BLOCK>>>
                        (
                            nPatchFaces,
                            phiPtr,
                            massInPtr,
                            adjustableMassOutPtr
                        );
                    }
                }
            }
        }

        massInFld.copyOut(&massIn);
        fixedMassOutFld.copyOut(&fixedMassOut);
        adjustableMassOutFld.copyOut(&adjustableMassOut);

        // Calculate the total flux in the domain, used for normalisation
        scalar totalFlux =  VSMALL + phi.internalField().normL1();

        reduce(massIn, sumOp<scalar>());
        reduce(fixedMassOut, sumOp<scalar>());
        reduce(adjustableMassOut, sumOp<scalar>());

        scalar massCorr;
        scalar magAdjustableMassOut = mag(adjustableMassOut);

        if
        (
            magAdjustableMassOut > VSMALL
         && magAdjustableMassOut/totalFlux > SMALL
        )
        {
            massCorr = (massIn - fixedMassOut)/adjustableMassOut;
        }
        else if (mag(fixedMassOut - massIn)/totalFlux > 1e-8)
        {
            FatalErrorInFunction
                << "Continuity error cannot be removed by adjusting the"
                   " outflow.\nPlease check the velocity boundary conditions"
                   " and/or run potentialFoam to initialise the outflow." << nl
                << "Total flux              : " << totalFlux << nl
                << "Specified mass inflow   : " << massIn << nl
                << "Specified mass outflow  : " << fixedMassOut << nl
                << "Adjustable mass outflow : " << adjustableMassOut << nl
                << exit(FatalError);
        }

        for (label patchi=0; patchi<numPatches; ++patchi)
        {
            if (!phi.boundaryField()[patchi].coupled())
            {
                if (!U.boundaryField()[patchi].fixesValue() || false /*|| isA<inletOutletFvPatchVectorField>(Up)*/)
                {
                    scalar* phiPtr = phi.boundaryField()[patchi].data();
                    const label nPatchFaces = phi.boundaryField()[patchi].size();
                    const label numBlocks = (nPatchFaces + NUM_THREADS_PER_BLOCK - 1) / NUM_THREADS_PER_BLOCK;
                    if (numBlocks)
                    {
                        cudaAdjustPhi<<<numBlocks, NUM_THREADS_PER_BLOCK>>>
                        (
                            nPatchFaces,
                            massCorr,
                            phiPtr
                        );
                    }
                }
            }
        }

        return mag(massIn)/totalFlux < SMALL
            && mag(fixedMassOut)/totalFlux < SMALL
            && mag(adjustableMassOut)/totalFlux < SMALL;
    }

    return false;
}

// ************************************************************************* //

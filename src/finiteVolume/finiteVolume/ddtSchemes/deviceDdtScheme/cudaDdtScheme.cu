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

#include "kernels.H"
#include "global.cuh"
#include "deviceField.H"
#include "deviceDdtScheme.H"
#include "deviceSurfaceField.H"
#include "deviceVolumeField.H"

// * * * * * * * * * * * * * * * * CUDA Kernels  * * * * * * * * * * * * * * //

template<int nComps>
__global__
void cudaFvcDdtPhiCoeff
(
    const int nFaces,
    const double small,
    const double * const phiPtr,
    const double * const phiCorrPtr,
    double * const ddtCouplingCoeff
)
{
    int facei = blockIdx.x * blockDim.x + threadIdx.x;
    if (facei < nFaces)
    {
        double magPhiCorr = 0.0;
        double magPhi = 0.0;
        for (int cmpt = 0; cmpt < nComps; ++cmpt)
        {
            magPhi += phiPtr[nComps*facei+cmpt]*
                        phiPtr[nComps*facei+cmpt];
            magPhiCorr += phiCorrPtr[nComps*facei+cmpt]*
                            phiCorrPtr[nComps*facei+cmpt];
        }
        magPhi = std::sqrt(magPhi);
        magPhiCorr = sqrt(magPhiCorr);
        ddtCouplingCoeff[facei] -= min
        (
            magPhiCorr/(magPhi + small), 1.0
        );
    }
}

// * * * * * * * * * * * *  Public Member Functions * * * * * * * * * * * *  //

namespace Foam
{

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

namespace fv
{


template<template<class> class deviceField, class Type>
tmp<deviceSurfaceField<deviceField, scalar>> deviceDdtScheme<deviceField, Type>::fvcDdtPhiCoeff
(
    const deviceVolumeField<deviceField, Type>& U,
    const typename deviceDdtScheme<deviceField, Type>::fluxFieldType& phi,
    const typename deviceDdtScheme<deviceField, Type>::fluxFieldType& phiCorr
)
{
    if (fv::debug)
    {
        InfoInFunction << "Using standard version" << endl;
    }

    tmp<deviceSurfaceField<deviceField, scalar>> tddtCouplingCoeff
    (
        new deviceSurfaceField<deviceField, scalar>
        (
            "ddtCouplingCoeff",
            U.mesh(),
            scalar(1)
        )
    );

    deviceSurfaceField<deviceField, scalar>& ddtCouplingCoeff = tddtCouplingCoeff.ref();

    if (ddtPhiCoeff_ < 0)
    {
        // Internal field
        const label nComps = pTraits<typename flux<Type>::type>::nComponents;
        const label nFaces = phi.mesh().nInternalFaces();
        const double * phiPtr = reinterpret_cast<const double *>(phi.internalField().cdata());
        const double * phiCorrPtr = reinterpret_cast<const double *>(phiCorr.internalField().cdata());
        double * ddtCouplingCoeffPtr = ddtCouplingCoeff.internalField().data();
        int numBlocks = (nFaces + NUM_THREADS_PER_BLOCK - 1) / NUM_THREADS_PER_BLOCK;
        cudaFvcDdtPhiCoeff<nComps><<<numBlocks, NUM_THREADS_PER_BLOCK>>>
        (
            nFaces,
            SMALL,
            phiPtr,
            phiCorrPtr,
            ddtCouplingCoeffPtr
        );
        CHECK_LAST_CUDA_ERROR();
        deviceSynchronize();
        // Patch fields
        for (label patchi = 0; patchi < phi.boundaryField().numPatches(); ++patchi)
        {
            const label nFaces = phi.boundaryField()[patchi].size();
            if (nFaces)
            {
                const double * phiPtr = reinterpret_cast<const double *>(phi.boundaryField()[patchi].cdata());
                const double * phiCorrPtr = reinterpret_cast<const double *>(phiCorr.boundaryField()[patchi].cdata());
                double * ddtCouplingCoeffPtr = ddtCouplingCoeff.boundaryField()[patchi].data();
                int numBlocks = (nFaces + NUM_THREADS_PER_BLOCK - 1) / NUM_THREADS_PER_BLOCK;
                cudaFvcDdtPhiCoeff<nComps><<<numBlocks, NUM_THREADS_PER_BLOCK>>>
                (
                    nFaces,
                    SMALL,
                    phiPtr,
                    phiCorrPtr,
                    ddtCouplingCoeffPtr
                );
                CHECK_LAST_CUDA_ERROR();
                deviceSynchronize();
            }
        }
    }
    else
    {
        // Internal field
        ddtCouplingCoeff.internalField() = ddtPhiCoeff_;

        // Patch fields
        for (label patchi = 0; patchi < phi.boundaryField().numPatches(); ++patchi)
        {
            ddtCouplingCoeff.boundaryField()[patchi] = ddtPhiCoeff_;
        }
    }

    auto& ccbf = ddtCouplingCoeff.boundaryField();

    for(label patchi = 0; patchi < U.boundaryField().numPatches(); ++patchi)
    {
        if
        (
            U.boundaryField()[patchi].fixesValue()
         || isA<cyclicAMIFvPatch>(U.mesh().openFoamMesh().boundary()[patchi])
        )
        {
            ccbf[patchi] = 0.0;
        }
    }

    /* if (debug > 1)
    {
        InfoInFunction
            << "ddtCouplingCoeff mean max min = "
            << gAverage(ddtCouplingCoeff.primitiveField())
            << " " << gMax(ddtCouplingCoeff.primitiveField())
            << " " << gMin(ddtCouplingCoeff.primitiveField())
            << endl;
    } */

    return tddtCouplingCoeff;
}

// * * * * * * * * * * * *  Explicit instantiations * * * * * * * * * * * *  //

#include "deviceDdtSchemes.C"

makedeviceDdtScheme(cudaField);

} // End namespace fv

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

} // End namespace Foam

// ************************************************************************* //


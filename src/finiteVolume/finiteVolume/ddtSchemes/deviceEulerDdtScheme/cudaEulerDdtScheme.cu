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

#include "deviceEulerDdtScheme.H"
#include "deviceFvMatrix.H"
#include "deviceVolumeField.H"
#include "kernels.H"
#include "cudaField.H"
#include "global.cuh"

// * * * * * * * * * * * * * * * * CUDA Kernels  * * * * * * * * * * * * * * //

template <int nComps>
__global__
void cudaFvmDdtInternal
(
    const int            nCells,
    const double         rDeltaT,
    const double * const Vsc,
    const double * const vfold,
          double * const diag,
          double * const source

)
{
    int celli = blockIdx.x * blockDim.x + threadIdx.x;
    if (celli < nCells)
    {
        const double rDeltaTxVsc = rDeltaT * Vsc[celli];
        diag[celli] = rDeltaTxVsc;
        for (int cmpt=0; cmpt < nComps; ++cmpt)
        {
            source[cmpt + celli*nComps] = rDeltaTxVsc * vfold[cmpt + celli*nComps];
        }
    }
    return;
}

// * * * * * * * * * * * *  Public Member Functions * * * * * * * * * * * *  //

namespace Foam
{

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

namespace fv
{

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

template<template<class> class deviceField, class Type>
tmp<deviceFvMatrix<deviceField, Type>>
deviceEulerDdtScheme<deviceField, Type>::fvmDdt
(
    const deviceVolumeField<deviceField, Type>& vf
)
{
    Info << "Foam::fv::deviceEulerDdtScheme<deviceField, Type>::fvmDdt" << nl;

    tmp<deviceFvMatrix<deviceField, Type>> tfvm
    (
        new deviceFvMatrix<deviceField, Type>
        (
            vf
        )
    );

    deviceFvMatrix<deviceField, Type>& fvm = tfvm.ref();

    scalar rDeltaT = 1.0/mesh().time().deltaTValue();

    // missing old time cell volumes if the mesh is moving
    const label nComps = pTraits<Type>::nComponents;
    const double * const Vsc = vf.mesh().V().cdata();
    const double * const vfold = reinterpret_cast<const double*>(vf.oldTime().internalField().cdata());
    double * const diag = fvm.diag().data();
    double * const source = reinterpret_cast<double*>(fvm.source().data());
    int numBlocks       = (vf.mesh().nCells() + NUM_THREADS_PER_BLOCK - 1) / NUM_THREADS_PER_BLOCK;
    cudaFvmDdtInternal<nComps><<<numBlocks, NUM_THREADS_PER_BLOCK>>>
    (
        vf.mesh().nCells(),
        rDeltaT,
        Vsc,
        vfold,
        diag,
        source
    );
    CHECK_LAST_CUDA_ERROR();
    deviceSynchronize();

    return tfvm;
}

// * * * * * * * * * * * *  Explicit instantiations * * * * * * * * * * * *  //

template tmp<deviceFvMatrix<cudaField, scalar>>
deviceEulerDdtScheme<cudaField, scalar>::fvmDdt
(
    const deviceVolumeField<cudaField, scalar>& vf
);

template tmp<deviceFvMatrix<cudaField, vector>>
deviceEulerDdtScheme<cudaField, vector>::fvmDdt
(
    const deviceVolumeField<cudaField, vector>& vf
);

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

} // End namespace fv

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

} // End namespace Foam

// ************************************************************************* //




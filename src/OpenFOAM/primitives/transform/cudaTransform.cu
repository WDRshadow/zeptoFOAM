/*---------------------------------------------------------------------------*\
  =========                 |
  \\      /  F ield         | OpenFOAM: The Open Source CFD Toolbox
   \\    /   O peration     |
    \\  /    A nd           | www.openfoam.com
     \\/     M anipulation  |
-------------------------------------------------------------------------------
    Copyright (C) 2016 OpenFOAM Foundation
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

#include "deviceTransform.H"
#include "global.cuh"
#include "deviceField.H"

// * * * * * * * * * * * * * * * * CUDA Kernels  * * * * * * * * * * * * * * //

__global__
void cudaTransformTensorVector
(
    const int sizeF,
    const double * const tt,
          double * const vec
)
{
    for
    (
        int i = blockIdx.x * blockDim.x + threadIdx.x;
        i < sizeF;
        i += blockDim.x * gridDim.x
    )
    {
        const double vxOld = vec[i];
        const double vyOld = vec[i+1];
        const double vzOld = vec[i+2];
        for (int cmpt = 0; cmpt < 3; cmpt++)
        {
            vec[i+cmpt] = vxOld*tt[i+3*cmpt] + vyOld*tt[i+3*cmpt+1]+vzOld*tt[i+3*cmpt+2];
        }
    }
}
// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //
template<template<class> class deviceField>
void Foam::transform
(
    const deviceField<Foam::tensor>& tt,
    deviceField<Foam::vector>& v
)
{
    const int tensorSize = tt.size();
    int numBlocks = (tensorSize + 1) / NUM_THREADS_PER_BLOCK + 1;
    cudaTransformTensorVector<<<numBlocks, NUM_THREADS_PER_BLOCK>>>
    (
        tensorSize,
        reinterpret_cast<const double *>(tt.cdata()),
        reinterpret_cast<double *>(v.data())
    );
    CHECK_LAST_CUDA_ERROR();
}


// * * * * * * * * * * * *  Explicit instantiations * * * * * * * * * * * *  //

template void Foam::transform
(
    const Foam::cudaField<Foam::tensor>& tt,
    Foam::cudaField<Foam::scalar>& val
);
template void Foam::transform
(
    const Foam::cudaField<Foam::tensor>& tt,
    Foam::cudaField<Foam::vector>& v
);
template void Foam::transform
(
    const Foam::cudaField<Foam::tensor>& tt,
    Foam::cudaField<Foam::tensor>& val
);

// ************************************************************************* //

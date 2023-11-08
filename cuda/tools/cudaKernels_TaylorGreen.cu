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


#ifdef have_cuda
// ************************************************************************* //

#include "cudaKernels_TaylorGreen.cuh"

// * * * * * * * * * * * * * * * * CUDA Kernels  * * * * * * * * * * * * * * //

__global__
void TaylorGreen_kernel(int n, const double *x, double *p, double *U)
{
    const double om = 62.8318530717958623199592693708837032318115234375; // (2 * pi / 0.1)
    double xx, yy;
    int ii = blockIdx.x * blockDim.x + threadIdx.x;
    if ( ii < n )
    {
        xx = x[3*ii+0];
        yy = x[3*ii+1];
        U[3*ii]   =   cos(om * xx) * sin(om * yy);
        U[3*ii+1] = - sin(om * xx) * cos(om * yy);
        U[3*ii+2] =   0.0;
        p[ii]    = - 0.25 * (cos(2.0 * om * xx) + cos(2.0 * om * yy));
    }
    return;
}

// * * * * * * * * * * * * * *  Wrapper functions * * * * * * * * * * * * * * //

void cudaKernels::TaylorGreen(int n, const double *x, double *p, double *U)
{
    int numBlocks       = n / NUM_THREADS_PER_BLOCK + 1;
    TaylorGreen_kernel<<<numBlocks, NUM_THREADS_PER_BLOCK>>>(n, x, p, U);
    CHECK_LAST_CUDA_ERROR();
    return;
}

// ************************************************************************* //
#endif

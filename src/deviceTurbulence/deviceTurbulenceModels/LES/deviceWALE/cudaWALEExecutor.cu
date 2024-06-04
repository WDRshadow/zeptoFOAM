/*---------------------------------------------------------------------------*\
-------------------------------------------------------------------------------
    Copyright (C) 2023-2024 CINECA
-------------------------------------------------------------------------------
License
    This file is part of zeptoFOAM.

    zeptoFOAM is free software: you can redistribute it and/or modify
    it under the terms of the GNU General Public License as published by
    the Free Software Foundation, either version 3 of the License, or
    (at your option) any later version.

    zeptoFOAM is distributed in the hope that it will be useful, but
    WITHOUT ANY WARRANTY; without even the implied warranty of MERCHANTABILITY
    or FITNESS FOR A PARTICULAR PURPOSE.  See the GNU General Public License
    for more details.

    You should have received a copy of the GNU General Public License
    along with zeptoFOAM.
    If not, see <http://www.gnu.org/licenses/>.

\*---------------------------------------------------------------------------*/

#include "cudaWALEExecutor.H"
#include "cudaError.H"

// * * * * * * * * * * * * * * * * CUDA Kernels  * * * * * * * * * * * * * * //

__global__
void cudaSdWALE
(
    const int            sizeFld,
    const double * const gU,
          double * const sd
)
{
    // TENSOR OP REFERENCE
    // dev2 -> t - 2*sph(t);
    // sph -> 1.0/3.0*(t.xx() + t.yy() + t.zz());
    const int idx = blockIdx.x * blockDim.x + threadIdx.x;
    const int stride = gridDim.x * blockDim.x;
    for(int ti = idx; ti < sizeFld; ti += stride)

    {
        // Get the indices of the previous and the next cell
        double txx = gU[ti*9+0]*gU[ti*9+0] + gU[ti*9+1]*gU[ti*9+3] + gU[ti*9+2]*gU[ti*9+6];
        double txy = gU[ti*9+0]*gU[ti*9+1] + gU[ti*9+1]*gU[ti*9+4] + gU[ti*9+2]*gU[ti*9+7];
        double txz = gU[ti*9+0]*gU[ti*9+2] + gU[ti*9+1]*gU[ti*9+5] + gU[ti*9+2]*gU[ti*9+8];

        double tyx = gU[ti*9+3]*gU[ti*9+0] + gU[ti*9+4]*gU[ti*9+3] + gU[ti*9+5]*gU[ti*9+6];
        double tyy = gU[ti*9+3]*gU[ti*9+1] + gU[ti*9+4]*gU[ti*9+4] + gU[ti*9+5]*gU[ti*9+7];
        double tyz = gU[ti*9+3]*gU[ti*9+2] + gU[ti*9+4]*gU[ti*9+5] + gU[ti*9+5]*gU[ti*9+8];

        double tzx = gU[ti*9+6]*gU[ti*9+0] + gU[ti*9+7]*gU[ti*9+3] + gU[ti*9+8]*gU[ti*9+6];
        double tzy = gU[ti*9+6]*gU[ti*9+1] + gU[ti*9+7]*gU[ti*9+4] + gU[ti*9+8]*gU[ti*9+7];
        double tzz = gU[ti*9+6]*gU[ti*9+2] + gU[ti*9+7]*gU[ti*9+5] + gU[ti*9+8]*gU[ti*9+8];

        sd[ti*9+0] = txx - (txx+tyy+tzz)/3.0;
        sd[ti*9+1] = 0.5*(txy+tyx);
        sd[ti*9+2] = 0.5*(txz+tzx);
        sd[ti*9+4] = tyy - (txx+tyy+tzz)/3.0;
        sd[ti*9+5] = 0.5*(tyz+tzy);
        sd[ti*9+8] = tzz - (txx+tyy+tzz)/3.0;
    }

    return;
}

__global__
void cudaDivArgWALE
(
    const int            sizeFld,
    const double * const gU,
    const double * const nuEff,
          double * const divArg
)
{
    // TENSOR OP REFERENCE
    // dev2 -> t - 2*sph(t);
    // sph -> 1.0/3.0*(t.xx() + t.yy() + t.zz());
    const int idx = blockIdx.x * blockDim.x + threadIdx.x;
    const int stride = gridDim.x * blockDim.x;
    for(int fldi = idx; fldi < sizeFld; fldi += stride)

    {
        // Get the indices of the previous and the next cell
        double sph2 = 2.0/3.0*(gU[fldi*9+0]+gU[fldi*9+4]+gU[fldi*9+8]);
        double nuCalc = nuEff[fldi];
        divArg[fldi*9 + 0] = nuCalc*(gU[fldi*9 + 0] - sph2);
        divArg[fldi*9 + 1] = nuCalc*(gU[fldi*9 + 3]);
        divArg[fldi*9 + 2] = nuCalc*(gU[fldi*9 + 6]);
        divArg[fldi*9 + 3] = nuCalc*(gU[fldi*9 + 1]);
        divArg[fldi*9 + 4] = nuCalc*(gU[fldi*9 + 4] - sph2);
        divArg[fldi*9 + 5] = nuCalc*(gU[fldi*9 + 7]);
        divArg[fldi*9 + 6] = nuCalc*(gU[fldi*9 + 2]);
        divArg[fldi*9 + 7] = nuCalc*(gU[fldi*9 + 5]);
        divArg[fldi*9 + 8] = nuCalc*(gU[fldi*9 + 8] - sph2);
    }

    return;
}

__global__
void cudaMagSqrGUWALE
(
    const int            sizeFld,
    const double * const gU,
    const double * const sd,
          double * const magSqrSdVf,
          double * const magSqrSymmGU
)
{
    const int idx = blockIdx.x * blockDim.x + threadIdx.x;
    const int stride = gridDim.x * blockDim.x;
    for(int ti = idx; ti < sizeFld; ti += stride)

    {
       magSqrSdVf[ti] = pow(sd[9*ti+0],2) + 2*pow(sd[9*ti+1],2) + 2*pow(sd[9*ti+2],2)
                                          +   pow(sd[9*ti+4],2) + 2*pow(sd[9*ti+5],2)
                                                                +   pow(sd[9*ti+8],2);

       magSqrSymmGU[ti] =   pow(gU[9*ti+0],2)
                        + 2*pow(0.5*(gU[9*ti+1] + gU[9*ti+3]),2)
                        + 2*pow(0.5*(gU[9*ti+2]+gU[9*ti+6]),2)
                        +   pow(gU[9*ti+4],2)
                        + 2*pow(0.5*(gU[9*ti+5]+gU[9*ti+7]),2)
                        +   pow(gU[9*ti+8],2);
    }

    return;
}

__global__
void cudaKRetWALE
(
    const int            sizeFld,
    const double            Ck,
    const double            Cw,
    const double         small,
    const double * const delta,
    const double * const magSqrSd,
    const double * const magSqrSymmGU,
    double * kRet
)
{
    const int idx = blockIdx.x * blockDim.x + threadIdx.x;
    const int stride = gridDim.x * blockDim.x;
    for(int ti = idx; ti < sizeFld; ti += stride)

    {
        kRet[ti] = pow(pow(Cw,2.)*delta[ti]/Ck,2.0)*
        (
            pow(magSqrSd[ti],3.0)
            /(
                pow(pow(magSqrSymmGU[ti],5.0/2.0)
                        + pow(magSqrSd[ti],5.0/4.0),2.0)
                + small
             )
        );
    }

    return;
}

__global__
void cudaNutWALE
(
    const int            sizeFld,
    const double            Ck,
    const double * const delta,
    const double * const k,
    double * nut
)
{
    const int idx = blockIdx.x * blockDim.x + threadIdx.x;
    const int stride = gridDim.x * blockDim.x;
    for(int ti = idx; ti < sizeFld; ti += stride)

    {
        nut[ti] = Ck*delta[ti]*sqrt(k[ti]);
    }

    return;
}

// * * * * * * * * * * * * Public Member Functions * * * * * * * * * * * * * //

void Foam::cudaWALEExecutor::SdWALE
(
    const deviceField<tensor>& gradU,
    deviceField<tensor>& sdVf
) const
{
    const label size = sdVf.size();
    if (size)
    {
        int numBlocks = (size + NUM_THREADS_PER_BLOCK - 1) / NUM_THREADS_PER_BLOCK;
        cudaSdWALE<<<numBlocks, NUM_THREADS_PER_BLOCK>>>
        (
            size,
            reinterpret_cast<const double*>(gradU.cdata()),
            reinterpret_cast<double*>(sdVf.data())
        );
        CHECK_LAST_CUDA_ERROR();
    }
    return;
}

void Foam::cudaWALEExecutor::magSqrGUWALE
(
    const deviceField<tensor>& gradU,
    const deviceField<tensor>& sdVf,
    deviceField<scalar>& magSqrSdVf,
    deviceField<scalar>& magSqrSymmGU
) const
{
    const label size = sdVf.size();
    if (size)
    {
        int numBlocks = (size + NUM_THREADS_PER_BLOCK - 1) / NUM_THREADS_PER_BLOCK;
        cudaMagSqrGUWALE<<<numBlocks, NUM_THREADS_PER_BLOCK>>>
        (
            size,
            reinterpret_cast<const double*>(gradU.cdata()),
            reinterpret_cast<const double*>(sdVf.cdata()),
            magSqrSdVf.data(),
            magSqrSymmGU.data()
        );
        CHECK_LAST_CUDA_ERROR();
    }
    return;
}

void Foam::cudaWALEExecutor::kRetWALE
(
    const scalar Ck,
    const scalar Cw,
    const deviceField<scalar>& delta,
    const deviceField<scalar>& magSqrSdVf,
    const deviceField<scalar>& magSqrSymmGU,
    deviceField<scalar>& kRet
) const
{
    int size = kRet.size();
    if (size)
    {
        int numBlocks = (size + NUM_THREADS_PER_BLOCK - 1) / NUM_THREADS_PER_BLOCK;
        cudaKRetWALE<<<numBlocks, NUM_THREADS_PER_BLOCK>>>
        (
            size,
            Ck,
            Cw,
            SMALL,
            delta.cdata(),
            magSqrSdVf.cdata(),
            magSqrSymmGU.cdata(),
            kRet.data()
        );
        CHECK_LAST_CUDA_ERROR();
    }
    return;
}

void Foam::cudaWALEExecutor::divArgWALE
(
    const deviceField<scalar>& nuEff,
    const deviceField<tensor>& gradU,
    deviceField<tensor>& divArg
) const
{
    const label size = gradU.size();
    if (size)
    {
        const int numBlocks = (size + NUM_THREADS_PER_BLOCK - 1) / NUM_THREADS_PER_BLOCK;
        cudaDivArgWALE<<<numBlocks, NUM_THREADS_PER_BLOCK>>>
        (
            size,
            reinterpret_cast<const double*>(gradU.cdata()),
            nuEff.cdata(),
            reinterpret_cast<double*>(divArg.data())
        );
        CHECK_LAST_CUDA_ERROR();
    }
    return;
}

void Foam::cudaWALEExecutor::correctNut
(
    const scalar Ck,
    const deviceField<scalar>& delta,
    const deviceField<scalar>& k,
    deviceField<scalar>& nut
) const
{
    const int size = k.size();
    if (size)
    {
        const int numBlocks = (size + NUM_THREADS_PER_BLOCK - 1) / NUM_THREADS_PER_BLOCK;
        cudaNutWALE<<<numBlocks, NUM_THREADS_PER_BLOCK>>>
        (
            size,
            Ck,
            delta.cdata(),
            k.cdata(),
            nut.data()
        );
        CHECK_LAST_CUDA_ERROR();
    }
    return;
}

// * * * * * * * * * * * * * Explicit instantiations  * * * * * * * * * * * //

// ************************************************************************* //

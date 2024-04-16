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

#include "devicefvm.H"
#include "devicefvc.H"
#include "global.cuh"
#include "kernels.H"
#include "deviceWALE.C"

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
    int ti = blockIdx.x * blockDim.x + threadIdx.x;
    if (ti < sizeFld)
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
    int fldi = blockIdx.x * blockDim.x + threadIdx.x;
    if (fldi < sizeFld)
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
          double * const magSqrSd,
          double * const magSqrSymmGU
)
{
    int ti = blockIdx.x * blockDim.x + threadIdx.x;
    if (ti < sizeFld)
    {
       magSqrSd[ti] = pow(sd[9*ti+0],2) + 2*pow(sd[9*ti+1],2) + 2*pow(sd[9*ti+2],2)
                                         +   pow(sd[9*ti+4],2) + 2*pow(sd[9*ti+5],2)
                                                                +   pow(sd[9*ti+8],2);

       magSqrSymmGU[ti] = pow(gU[9*ti+0],2)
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
    const double            Cw,
    const double            Ck,
    const double         small,
    const double * const delta,
    const double * const magSqrSd,
    const double * const magSqrSymmGU,
    double * kRet
)
{
    int ti = blockIdx.x * blockDim.x + threadIdx.x;
    if (ti < sizeFld)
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
    int ti = blockIdx.x * blockDim.x + threadIdx.x;
    if (ti < sizeFld)
    {
        nut[ti] = Ck*delta[ti]*sqrt(k[ti]);
    }

    return;
}

// * * * * * * * * * * * *  Public Member Functions * * * * * * * * * * * *  //
Foam::tmp<Foam::deviceVolumeField<Foam::tensor>> Foam::deviceWALE::Sd
(
    const deviceVolumeField<tensor>& gradU
) const
{
    tmp<deviceVolumeField<tensor>> sdVf(new deviceVolumeField<tensor>("sd", gradU.mesh(), tensor()));

    label internalSize = sdVf().internalField().size();
    label numPatches = sdVf().boundaryField().numPatches();

    int numBlocks = (internalSize + NUM_THREADS_PER_BLOCK - 1) / NUM_THREADS_PER_BLOCK;

    cudaSdWALE<<<numBlocks, NUM_THREADS_PER_BLOCK>>>
    (
        internalSize,
        reinterpret_cast<const double*>(gradU.internalField().cdata()),
        reinterpret_cast<double*>(sdVf.ref().internalField().data())
    );
    CHECK_LAST_CUDA_ERROR();

    for (label patchi=0; patchi<numPatches; ++patchi)
    {
        int boundarySize = sdVf().boundaryField()[patchi].size();
        if (boundarySize)
        {
            int numBlocks = (boundarySize + NUM_THREADS_PER_BLOCK - 1) / NUM_THREADS_PER_BLOCK;

            cudaSdWALE<<<numBlocks, NUM_THREADS_PER_BLOCK>>>
            (
                boundarySize,
                reinterpret_cast<const double*>(gradU.boundaryField()[patchi].cdata()),
                reinterpret_cast<double*>(sdVf.ref().boundaryField()[patchi].data())
            );
            CHECK_LAST_CUDA_ERROR();
        }
    }
    deviceSynchronize();

    return sdVf;
    //return devSymm(gradU & gradU);
}

Foam::tmp<Foam::deviceVolumeField<Foam::scalar>> Foam::deviceWALE::k
(
    const deviceVolumeField<tensor>& gradU
) const
{
    tmp<deviceVolumeField<scalar>> magSqrSdVf(new deviceVolumeField<scalar>("magSqrSd", gradU.mesh(), 0.0));
    tmp<deviceVolumeField<scalar>> magSqrSymmGU(new deviceVolumeField<scalar>("magSqrSymmGU", gradU.mesh(), 0.0));
    tmp<deviceVolumeField<tensor>> sdVf(Sd(gradU));

    label internalSize = sdVf().internalField().size();
    label numPatches = sdVf().boundaryField().numPatches();

    int numBlocks = (internalSize + NUM_THREADS_PER_BLOCK - 1) / NUM_THREADS_PER_BLOCK;

    cudaMagSqrGUWALE<<<numBlocks, NUM_THREADS_PER_BLOCK>>>
    (
        internalSize,
        reinterpret_cast<const double*>(gradU.internalField().cdata()),
        reinterpret_cast<const double*>(sdVf().internalField().cdata()),
        magSqrSdVf.ref().internalField().data(),
        magSqrSymmGU.ref().internalField().data()
    );
    CHECK_LAST_CUDA_ERROR();

    for (label patchi=0; patchi<numPatches; ++patchi)
    {
        int boundarySize = sdVf().boundaryField()[patchi].size();
        if (boundarySize)
        {
            int numBlocksB = (boundarySize + NUM_THREADS_PER_BLOCK - 1) / NUM_THREADS_PER_BLOCK;
            cudaMagSqrGUWALE<<<numBlocksB, NUM_THREADS_PER_BLOCK>>>
            (
                boundarySize,
                reinterpret_cast<const double*>(gradU.boundaryField()[patchi].cdata()),
                reinterpret_cast<const double*>(sdVf().boundaryField()[patchi].cdata()),
                magSqrSdVf.ref().boundaryField()[patchi].data(),
                magSqrSymmGU.ref().boundaryField()[patchi].data()
            );
            CHECK_LAST_CUDA_ERROR();
        }
    }
    deviceSynchronize();

    tmp<deviceVolumeField<scalar>> kRet(new deviceVolumeField<scalar>("kRet", gradU.mesh(), 0.0));

    cudaKRetWALE<<<numBlocks, NUM_THREADS_PER_BLOCK>>>
    (
        internalSize,
        double(Cw_),
        double(Ck_),
        SMALL,
        this->delta().internalField().cdata(),
        magSqrSdVf().internalField().cdata(),
        magSqrSymmGU().internalField().cdata(),
        kRet.ref().internalField().data()
    );
    CHECK_LAST_CUDA_ERROR();

    for (label patchi=0; patchi<numPatches; ++patchi)
    {
        int boundarySize = kRet().boundaryField()[patchi].size();
        if (boundarySize)
        {
            int numBlocksB = (boundarySize + NUM_THREADS_PER_BLOCK - 1) / NUM_THREADS_PER_BLOCK;
            cudaKRetWALE<<<numBlocksB, NUM_THREADS_PER_BLOCK>>>
            (
                boundarySize,
                double(Cw_),
                double(Ck_),
                SMALL,
                this->delta().boundaryField()[patchi].cdata(),
                magSqrSdVf().boundaryField()[patchi].cdata(),
                magSqrSymmGU().boundaryField()[patchi].cdata(),
                kRet.ref().boundaryField()[patchi].data()
            );
            CHECK_LAST_CUDA_ERROR();
        }
    }

    deviceSynchronize();
    return kRet;
}

Foam::tmp<Foam::deviceFvMatrix<Foam::vector>> Foam::deviceWALE::divDevReff
(
    const deviceVolumeField<vector>& U
)
{
    deviceVolumeField<tensor> divArg("(nuEff*dev2(T(grad(U))))", U.mesh(), tensor());
    tmp<deviceVolumeField<scalar>> nuEff(this->nuEff());
    const tmp<deviceVolumeField<tensor>> gradU(devicefvc::grad(U));
    label internalSize = U.internalField().size();
    label numPatches = U.boundaryField().numPatches();

    int numBlocks = (internalSize + NUM_THREADS_PER_BLOCK - 1) / NUM_THREADS_PER_BLOCK;

    cudaDivArgWALE<<<numBlocks, NUM_THREADS_PER_BLOCK>>>
    (
        internalSize,
        reinterpret_cast<const double*>(gradU().internalField().cdata()),
        nuEff().internalField().cdata(),
        reinterpret_cast<double*>(divArg.internalField().data())
    );
    CHECK_LAST_CUDA_ERROR();
    deviceSynchronize();

    for (label patchi=0; patchi<numPatches; ++patchi)
    {
        int boundarySize = gradU().boundaryField()[patchi].size();
        if (boundarySize)
        {
            int numBlocks = (boundarySize + NUM_THREADS_PER_BLOCK - 1) / NUM_THREADS_PER_BLOCK;

            cudaDivArgWALE<<<numBlocks, NUM_THREADS_PER_BLOCK>>>
            (
                boundarySize,
                reinterpret_cast<const double*>(gradU().boundaryField()[patchi].cdata()),
                nuEff().boundaryField()[patchi].cdata(),
                reinterpret_cast<double*>(divArg.boundaryField()[patchi].data())
            );
            CHECK_LAST_CUDA_ERROR();
        }
    }
    deviceSynchronize();
    return
    (
      - devicefvc::div(divArg)
      - devicefvm::laplacian(this->nuEff()(), U)
      //- devicefvc::div(this->nuEff()*dev2(T(devicefvc::grad(U))))
      //- devicefvm::laplacian(this->nuEff(), U)
    );
}

void Foam::deviceWALE::correctNut()
{
    const tmp<deviceVolumeField<scalar>> k(this->k(devicefvc::grad(this->U_)));
    //this->nut_ = Ck_*this->delta()*sqrt(this->k(fvc::grad(this->U_)));

    label internalSize = k().internalField().size();
    label numPatches = k().boundaryField().numPatches();

    int numBlocks = (internalSize + NUM_THREADS_PER_BLOCK - 1) / NUM_THREADS_PER_BLOCK;

    cudaNutWALE<<<numBlocks, NUM_THREADS_PER_BLOCK>>>
    (
        internalSize,
        Ck_,
        this->delta().internalField().cdata(),
        k().internalField().cdata(),
        this->nut_.internalField().data()
    );
    CHECK_LAST_CUDA_ERROR();

    for (label patchi=0; patchi<numPatches; ++patchi)
    {
        int boundarySize = k().boundaryField()[patchi].size();
        if (boundarySize)
        {
            int numBlocksB = (boundarySize + NUM_THREADS_PER_BLOCK - 1) / NUM_THREADS_PER_BLOCK;

            cudaNutWALE<<<numBlocksB, NUM_THREADS_PER_BLOCK>>>
            (
                boundarySize,
                Ck_,
                this->delta().boundaryField()[patchi].cdata(),
                k().boundaryField()[patchi].cdata(),
                this->nut_.boundaryField()[patchi].data()
            );
            CHECK_LAST_CUDA_ERROR();
        }
    }
    deviceSynchronize();
    this->nut_.correctBoundaryConditions();
    //BasicTurbulenceModel::correctNut();
}

// * * * * * * * * * * * *  Explicit instantiations * * * * * * * * * * * *  //

// ************************************************************************* //

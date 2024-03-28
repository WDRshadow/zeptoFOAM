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

#include "global.cuh"
#include "kernels.H"
#include "deviceWALE.C"

// * * * * * * * * * * * * * * * * CUDA Kernels  * * * * * * * * * * * * * * //

__global__
void cudaDivArgWALE
(
    const int            nInternalFld,
    const double * const gU,
    const double * const nuEff,
          double * const divArg
)
{
	// TENSOR OP REFERENCE
	// dev2 -> t - 2*sph(t);
	// sph -> 1.0/3.0*(t.xx() + t.yy() + t.zz());
    int fldi = blockIdx.x * blockDim.x + threadIdx.x;
    if (fldi < nInternalFld)
    {
        // Get the indices of the previous and the next cell
    	double sph2 = 2.0/3.0*(gU[fldi*9+0]+gU[fldi*9+4]+gU[fldi*9+8]);
        double nuCalc = nuEff[fldi];
    	divArg[fldi*9 + 0] = nuCalc*(gU[fldi*9 + 0] - sph2);
        divArg[fldi*9 + 1] = nuCalc*(gU[fldi*9 + 3] - sph2);
        divArg[fldi*9 + 2] = nuCalc*(gU[fldi*9 + 6] - sph2);
        divArg[fldi*9 + 3] = nuCalc*(gU[fldi*9 + 1] - sph2);
        divArg[fldi*9 + 4] = nuCalc*(gU[fldi*9 + 4] - sph2);
        divArg[fldi*9 + 5] = nuCalc*(gU[fldi*9 + 7] - sph2);
        divArg[fldi*9 + 6] = nuCalc*(gU[fldi*9 + 2] - sph2);
        divArg[fldi*9 + 7] = nuCalc*(gU[fldi*9 + 5] - sph2);
        divArg[fldi*9 + 8] = nuCalc*(gU[fldi*9 + 8] - sph2);
    }

    return;
}


// * * * * * * * * * * * *  Public Member Functions * * * * * * * * * * * *  //
Foam::tmp<Foam::deviceVolumeField<Foam::tensor>> Foam::deviceWALE::Sd
(
    const deviceVolumeField<tensor>& gradU
) const
{
	NotImplemented;
	return tmp<deviceVolumeField<tensor>>();
    //return devSymm(gradU & gradU);
}

Foam::tmp<Foam::deviceVolumeField<Foam::scalar>> Foam::deviceWALE::k
(
    const deviceVolumeField<tensor>& gradU
) const
{
	NotImplemented;
	return tmp<deviceVolumeField<scalar>>();
    //deviceVolumeField<deviceField,scalar> magSqrSd(magSqr(Sd(gradU)));

    //return tmp<deviceVolumeField<deviceField,scalar>>
    //(
    //    new deviceVolumeField<deviceField,scalar>
    //    (
    //        sqr(sqr(Cw_)*this->delta()/Ck_)*
    //        (
    //            pow3(magSqrSd)
    //           /(
    //               sqr
    //               (
    //                   pow(magSqr(symm(gradU)), 5.0/2.0)
    //                 + pow(magSqrSd, 5.0/4.0)
    //               )
    //             + SMALL
    //           )
    //        )
    //    )
    //);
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
        gradU().internalField().cdata(),
        nuEff().internalField().cdata(),
        divArg.internalField().data()
    );
    CHECK_LAST_CUDA_ERROR();
    deviceSynchronize();

    for (label patchi=0; patchi<numPatches; ++patchi)
    {
    	int boundarySize = gradU().boundaryField()[patchi].size();
        int numBlocks = (boundarySize + NUM_THREADS_PER_BLOCK - 1) / NUM_THREADS_PER_BLOCK;

        cudaDivArgWALE<<<numBlocks, NUM_THREADS_PER_BLOCK>>>
        (
            boundarySize,
            gradU().boundaryField()[patchi].cdata(),
            nuEff().boundaryField()[patchi].cdata(),
            divArg.boundaryField()[patchi].data()
        );
        CHECK_LAST_CUDA_ERROR();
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
	NotImplemented;
    //this->nut_ = Ck_*this->delta()*sqrt(this->k(fvc::grad(this->U_)));
    //this->nut_.correctBoundaryConditions();

    //BasicTurbulenceModel::correctNut();
}

// * * * * * * * * * * * *  Explicit instantiations * * * * * * * * * * * *  //

// ************************************************************************* //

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

#include "deviceFilteredLinear3V.C"
#include "deviceMesh.H"
#include "deviceGeometricField.H"
#include "devicefvcGrad.H"
#include "kernels.H"
#include "global.cuh"

// * * * * * * * * * * * * * * * * CUDA Kernels  * * * * * * * * * * * * * * //

__global__
void cuda3VWeightsCalculation
(
    const int            nElems,
    const double * const pCDWeights,
    const double * const pFlux,
          double * const pWeights
)
{
    int face = blockIdx.x * blockDim.x + threadIdx.x;
    if (face < nElems)
    {
        pWeights[face] =
            pWeights[face]*pCDWeights[face]
          + (1.0 - pWeights[face])*((pFlux[face] >= 0)? 1: 0);
    }

    return;
}

__global__
void cuda3VCalcLimiter
(
    const int            nElems,
    const double         k,
    const int *    const owners,
    const int *    const neighs,
    const double * const C,
    const double * const vf,
    const double * const gradc,
          double * const pLim
)
{
    int face = blockIdx.x * blockDim.x + threadIdx.x;
    if (face < nElems)
    {
        int own = owners[face];
        int nei = neighs[face];

        // Difference across face
        double dfVx = vf[nei*3     ] - vf[own*3    ];
        double dfVy = vf[nei*3 + 1 ] - vf[own*3 + 1];
        double dfVz = vf[nei*3 + 2 ] - vf[own*3 + 2];
        // Scalar difference across the face
        // in the direction in which the difference is largest
        double df = dfVx*dfVx + dfVy*dfVy + dfVz*dfVz; // & dfV;
        // Twice differences across face-neighbour cells
        // in the direction in which the face-difference is largest

        //v.x()*t.xx() + v.y()*t.yx() + v.z()*t.zx(),
        //v.x()*t.xy() + v.y()*t.yy() + v.z()*t.zy(),
        //v.x()*t.xz() + v.y()*t.yz() + v.z()*t.zz()
        double CinGcOx = (C[nei*3    ]-C[own*3    ])*gradc[own*9    ] +
                         (C[nei*3 + 1]-C[own*3 + 1])*gradc[own*9 + 3] +
                         (C[nei*3 + 2]-C[own*3 + 2])*gradc[own*9 + 6];
        double CinGcOy = (C[nei*3    ]-C[own*3    ])*gradc[own*9 + 1] +
                         (C[nei*3 + 1]-C[own*3 + 1])*gradc[own*9 + 4] +
                         (C[nei*3 + 2]-C[own*3 + 2])*gradc[own*9 + 7];
        double CinGcOz = (C[nei*3    ]-C[own*3    ])*gradc[own*9 + 2] +
                         (C[nei*3 + 1]-C[own*3 + 1])*gradc[own*9 + 5] +
                         (C[nei*3 + 2]-C[own*3 + 2])*gradc[own*9 + 8];
        double dP = 2*(dfVx*CinGcOx + dfVy*CinGcOy + dfVz*CinGcOz);
        double CinGcNx = (C[nei*3    ]-C[own*3    ])*gradc[nei*9    ] +
                         (C[nei*3 + 1]-C[own*3 + 1])*gradc[nei*9 + 3] +
                         (C[nei*3 + 2]-C[own*3 + 2])*gradc[nei*9 + 6];
        double CinGcNy = (C[nei*3    ]-C[own*3    ])*gradc[nei*9 + 1] +
                         (C[nei*3 + 1]-C[own*3 + 1])*gradc[nei*9 + 4] +
                         (C[nei*3 + 2]-C[own*3 + 2])*gradc[nei*9 + 7];
        double CinGcNz = (C[nei*3    ]-C[own*3    ])*gradc[nei*9 + 2] +
                         (C[nei*3 + 1]-C[own*3 + 1])*gradc[nei*9 + 5] +
                         (C[nei*3 + 2]-C[own*3 + 2])*gradc[nei*9 + 8];
        double dN = 2*(dfVx*CinGcNx + dfVy*CinGcNy + dfVz*CinGcNz);
        // Calculate the limiter
        double limiter = 1 - k*(dN - df)*(dP - df)/max(pow(dN + dP,2), 1.0e-15);

        // Limit the limiter between linear and upwind
        pLim[face] = (limiter < 0) ? 0 : (1 < limiter) ? 1 : limiter;
    }

    return;
}

__global__
void cuda3VCalcBouLimiter
(
    const int            nElems,
    const double         k,
    const double * const plPhiN,
    const double * const plPhiP,
    const double * const pGradcN,
    const double * const pGradcP,
    const double * const pd,
          double * const pLim
)
{
    int face = blockIdx.x * blockDim.x + threadIdx.x;
    if (face < nElems)
    {
           // Difference across face
           double dfVx = plPhiN[face*3     ] - plPhiP[face*3    ];
           double dfVy = plPhiN[face*3 + 1 ] - plPhiP[face*3 + 1];
           double dfVz = plPhiN[face*3 + 2 ] - plPhiP[face*3 + 2];
           // Scalar difference across the face
           // in the direction in which the difference is largest
           double df = dfVx*dfVx + dfVy*dfVy + dfVz*dfVz; // & dfV;
           // Twice differences across face-neighbour cells
           // in the direction in which the face-difference is largest

           //v.x()*t.xx() + v.y()*t.yx() + v.z()*t.zx(),
           //v.x()*t.xy() + v.y()*t.yy() + v.z()*t.zy(),
           //v.x()*t.xz() + v.y()*t.yz() + v.z()*t.zz()
           double pdInnpGPx = (pd[face*3    ])*pGradcP[face*9    ] +
                              (pd[face*3 + 1])*pGradcP[face*9 + 3] +
                              (pd[face*3 + 2])*pGradcP[face*9 + 6];
           double pdInnpGPy = (pd[face*3    ])*pGradcP[face*9 + 1] +
                              (pd[face*3 + 1])*pGradcP[face*9 + 4] +
                              (pd[face*3 + 2])*pGradcP[face*9 + 7];
           double pdInnpGPz = (pd[face*3    ])*pGradcP[face*9 + 2] +
                              (pd[face*3 + 1])*pGradcP[face*9 + 5] +
                              (pd[face*3 + 2])*pGradcP[face*9 + 8];
           double dP = 2*(dfVx*pdInnpGPx + dfVy*pdInnpGPy + dfVz*pdInnpGPz);
           double pdInnpGNx = (pd[face*3    ])*pGradcN[face*9    ] +
                              (pd[face*3 + 1])*pGradcN[face*9 + 3] +
                              (pd[face*3 + 2])*pGradcN[face*9 + 6];
           double pdInnpGNy = (pd[face*3    ])*pGradcN[face*9 + 1] +
                              (pd[face*3 + 1])*pGradcN[face*9 + 4] +
                              (pd[face*3 + 2])*pGradcN[face*9 + 7];
           double pdInnpGNz = (pd[face*3    ])*pGradcN[face*9 + 2] +
                              (pd[face*3 + 1])*pGradcN[face*9 + 5] +
                              (pd[face*3 + 2])*pGradcN[face*9 + 8];
           double dN = 2*(dfVx*pdInnpGNx + dfVy*pdInnpGNy + dfVz*pdInnpGNz);
           // Calculate the limiter
           double limiter = 1 - k*(dN - df)*(dP - df)/max(pow(dN + dP,2), 1e-15);

           // Limit the limiter between linear and upwind
           pLim[face] = (limiter < 0) ? 0 : (1 < limiter) ? 1 : limiter;
    }

    return;
}

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

template<>
Foam::tmp<Foam::deviceGeometricField<Foam::scalar, Foam::fvsPatchField, Foam::surfaceMesh>>
Foam::deviceFilteredLinear3V<Foam::vector>::weights
(
    const deviceVolVectorField& vf,
    const deviceSurfaceScalarField& CDweights,
    tmp<deviceSurfaceScalarField> tLimiter
) const
{
    // Note that here the weights field is initialised as the limiter
    // from which the weight is calculated using the limiter value
    deviceSurfaceScalarField& Weights = tLimiter.ref();

    deviceField<scalar>& pWeights = Weights.internalField();
    const deviceField<scalar>& CDweightsInt = CDweights.internalField();
    const deviceField<scalar>& faceFluxInt = faceFlux_().internalField();

    int numBlocks = (pWeights.size() + NUM_THREADS_PER_BLOCK - 1) / NUM_THREADS_PER_BLOCK;
    cuda3VWeightsCalculation<<<numBlocks, NUM_THREADS_PER_BLOCK>>>
    (
        pWeights.size(),
        CDweightsInt.cdata(),
        faceFluxInt.cdata(),
        pWeights.data()
    );
    CHECK_LAST_CUDA_ERROR();
    deviceSynchronize();

    deviceBoundaryField<scalar,GeometricBoundaryField<scalar,fvsPatchField,surfaceMesh>>&
    bWeights = Weights.boundaryField();

    for(label patchi=0; patchi<bWeights.numPatches(); patchi++)
    {
        deviceField<scalar>& pWeights = bWeights[patchi];

        if (pWeights.size())
        {
            const deviceField<scalar>& pCDweights = CDweights.boundaryField()[patchi];
            const deviceField<scalar>& pFaceFlux = faceFlux_().boundaryField()[patchi];

            int numBlocks = (pWeights.size() + NUM_THREADS_PER_BLOCK - 1) / NUM_THREADS_PER_BLOCK;
            cuda3VWeightsCalculation<<<numBlocks, NUM_THREADS_PER_BLOCK>>>
            (
                pWeights.size(),
                pCDweights.cdata(),
                pFaceFlux.cdata(),
                pWeights.data()
            );
            CHECK_LAST_CUDA_ERROR();
            deviceSynchronize();
        }
    }

    return tLimiter;
}

template<>
void Foam::deviceFilteredLinear3V<Foam::vector>::calcLimiter
(
    const deviceVolVectorField& vf,
    deviceSurfaceScalarField& tlimiterField
) const
{
    //typedef GeometricField<typename Limiter::phiType, fvPatchField, volMesh>
     //   VolFieldType;

    //typedef GeometricField<typename Limiter::gradPhiType, fvPatchField, volMesh>
    //    GradVolFieldType;

    typedef deviceVolVectorField volFieldType;
    typedef deviceGeometricField<tensor, fvPatchField, volMesh> GradVolFieldType;

    const deviceMesh& mesh = vf.mesh();

    //tmp<VolFieldType> tlPhi = LimitFunc<Type>()(phi);
    //const VolFieldType& lPhi = tlPhi();

    tmp<GradVolFieldType> tgradc(devicefvc::grad(vf));
    const GradVolFieldType& gradc = tgradc();

    const deviceSurfaceScalarField& CDweights = vf.mesh().deviceSurfaceInterpolation::weights();
    const deviceSurfaceVectorField& deltas = vf.mesh().deviceSurfaceInterpolation::delta();

    const deviceField<label>& owner = mesh.owner();
    const deviceField<label>& neighbour = mesh.neighbour();
    const deviceField<vector>& C = mesh.C().internalField();
    const deviceField<vector>& vfInt = vf.internalField();
    const deviceField<tensor>& gradcInt = gradc.internalField();
    deviceField<scalar>& pLim = tlimiterField.internalField();

    int numBlocks = (pLim.size() + NUM_THREADS_PER_BLOCK - 1) / NUM_THREADS_PER_BLOCK;
    cuda3VCalcLimiter<<<numBlocks, NUM_THREADS_PER_BLOCK>>>
    (
        pLim.size(),
        this->k_,
        owner.cdata(),
        neighbour.cdata(),
        reinterpret_cast<const double*>(C.cdata()),
        reinterpret_cast<const double*>(vfInt.cdata()),
        reinterpret_cast<const double*>(gradcInt.cdata()),
        pLim.data()
    );
    CHECK_LAST_CUDA_ERROR();
    deviceSynchronize();


    deviceBoundaryField<scalar,GeometricBoundaryField<scalar,fvsPatchField,surfaceMesh>>&
    bLim = tlimiterField.boundaryField();

    for(label patchi=0; patchi<bLim.numPatches(); patchi++)
    {
        deviceField<scalar>& pbLim = bLim[patchi];

        if (bLim[patchi].coupled())
        {
           // const deviceField<scalar>& pCDweights = CDweights.boundaryField()[patchi];
           // const deviceField<scalar>& pFaceFlux =
           //     this->faceFlux_.boundaryField()[patchi];

            const deviceField<vector> plPhiP
            (
                vf.boundaryField()[patchi].patchInternalField()
            );
            const deviceField<vector> plPhiN
            (
                vf.boundaryField()[patchi].patchNeighbourField()
            );
            const deviceField<tensor> pGradcP
            (
                gradc.boundaryField()[patchi].patchInternalField()
            );
            const deviceField<tensor> pGradcN
            (
                gradc.boundaryField()[patchi].patchNeighbourField()
            );

            // Build the d-vectors
            deviceField<vector> pd(deltas.boundaryField()[patchi]);

            int numBlocks = (pbLim.size() + NUM_THREADS_PER_BLOCK - 1) / NUM_THREADS_PER_BLOCK;
            cuda3VCalcBouLimiter<<<numBlocks, NUM_THREADS_PER_BLOCK>>>
            (
                pbLim.size(),
                this->k_,
                reinterpret_cast<const double*>(plPhiN.cdata()),
                reinterpret_cast<const double*>(plPhiP.cdata()),
                reinterpret_cast<const double*>(pGradcN.cdata()),
                reinterpret_cast<const double*>(pGradcP.cdata()),
                reinterpret_cast<const double*>(pd.cdata()),
                pbLim.data()
            );
            CHECK_LAST_CUDA_ERROR();
            deviceSynchronize();
        }
        else
        {
            pbLim = 1.0;
        }
    }

    //tlimiterField.setOriented();
}

// * * * * * * * * * * * *  Explicit instantiations * * * * * * * * * * * *  //

template class Foam::deviceFilteredLinear3V<Foam::scalar>;
template class Foam::deviceFilteredLinear3V<Foam::vector>;
template class Foam::deviceFilteredLinear3V<Foam::tensor>;

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //



// ************************************************************************* //

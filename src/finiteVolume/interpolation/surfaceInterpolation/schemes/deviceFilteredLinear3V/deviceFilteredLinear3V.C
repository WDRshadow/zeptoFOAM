/*---------------------------------------------------------------------------*\
  =========                 |
  \\      /  F ield         | OpenFOAM: The Open Source CFD Toolbox
   \\    /   O peration     |
    \\  /    A nd           | www.openfoam.com
     \\/     M anipulation  |
-------------------------------------------------------------------------------
    Copyright (C) 2011 OpenFOAM Foundation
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

Description
    Central-differencing interpolation scheme class

\*---------------------------------------------------------------------------*/

#include "deviceFilteredLinear3V.H"
#include "fvMesh.H"
#include "kernels.H"

#ifdef have_cuda
template<class Type>Foam::deviceFilteredLinear3VExecutor Foam::deviceFilteredLinear3V<Type>::exec_ = cudaFilteredLinear3VExecutor();
#else
template<class Type>Foam::deviceFilteredLinear3VExecutor Foam::deviceFilteredLinear3V<Type>::exec_ = cpuFilteredLinear3VExecutor();
#endif

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

template<class Type>
Foam::tmp<Foam::deviceGeometricField<Foam::scalar, Foam::fvsPatchField, Foam::surfaceMesh>>
Foam::deviceFilteredLinear3V<Type>::limiter
(
    const deviceGeometricField<Type, fvPatchField, volMesh>& vf
) const
{
    tmp<deviceSurfaceScalarField> tlimiterField
    (
        new deviceSurfaceScalarField
        (
            "tlimiterField",
            vf.mesh()
        )
    );

    this->calcLimiter(vf, tlimiterField.ref());

    return tlimiterField;
}

template<class Type>
Foam::tmp<Foam::deviceGeometricField<Foam::scalar, Foam::fvsPatchField, Foam::surfaceMesh>>
Foam::deviceFilteredLinear3V<Type>::weights
(
    const deviceGeometricField<Type, fvPatchField, volMesh>& vf,
    const deviceSurfaceScalarField& CDweights,
    tmp<deviceSurfaceScalarField> tLimiter
) const
{
    NotImplemented;
    return tLimiter;
}

template<class Type>
void Foam::deviceFilteredLinear3V<Type>::calcLimiter
(
    const deviceGeometricField<Type, fvPatchField, volMesh>& vf,
    deviceSurfaceScalarField& tlimiterField
) const
{
NotImplemented;
}

// * * * * * * * * * * * *  Explicit instantiations * * * * * * * * * * * *  //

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

    deviceField<scalar>& iWeights = Weights.internalField();
    const deviceField<scalar>& iCDweights = CDweights.internalField();
    const deviceField<scalar>& ifaceFlux = faceFlux_().internalField();

    std::visit
    (
        [
            &iWeights,
            &iCDweights,
            &ifaceFlux
        ]
        (const auto& exec)
        {
            exec.filteredLinear3VWeightsCalculation
            (
                iWeights,
                iCDweights,
                ifaceFlux
            );
        },
        exec_
    );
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

            std::visit
            (
                [
                    &pWeights,
                    &pCDweights,
                    &pFaceFlux
                ]
                (const auto& exec)
                {
                    exec.filteredLinear3VWeightsCalculation
                    (
                        pWeights,
                        pCDweights,
                        pFaceFlux
                    );
                },
                exec_
            );

        }
    }
    deviceSynchronize();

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

    const scalar k = this->k_;

    const deviceField<label>& owner = mesh.owner();
    const deviceField<label>& neighbour = mesh.neighbour();
    const deviceField<vector>& C = mesh.C().internalField();
    const deviceField<vector>& vfInt = vf.internalField();
    const deviceField<tensor>& igradc = gradc.internalField();
    deviceField<scalar>& pLim = tlimiterField.internalField();

    std::visit
    (
        [
            k,
            &owner,
            &neighbour,
            &C,
            &vfInt,
            &igradc,
            &pLim
        ]
        (const auto& exec)
        {
            exec.filteredLinear3VCalcLimiter
            (
                k,
                owner,
                neighbour,
                C,
                vfInt,
                igradc,
                pLim
            );
        },
        exec_
    );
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

            std::visit
            (
                [
                    k,
                    &plPhiP,
                    &plPhiN,
                    &pGradcP,
                    &pGradcN,
                    &pd,
                    &pbLim
                ]
                (const auto& exec)
                {
                    exec.filteredLinear3VCalcBouLimiter
                    (
                        k,
                        plPhiP,
                        plPhiN,
                        pGradcP,
                        pGradcN,
                        pd,
                        pbLim
                    );
                },
                exec_
            );

        }
        else
        {
            pbLim = 1.0;
        }
    }
    deviceSynchronize();

    //tlimiterField.setOriented();
}

// ************************************************************************* //

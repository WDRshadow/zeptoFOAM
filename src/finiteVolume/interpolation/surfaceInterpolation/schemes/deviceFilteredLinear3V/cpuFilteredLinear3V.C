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

#include "deviceFilteredLinear3V.C"
#include "deviceMesh.H"
#include "deviceSurfaceField.H"
#include "devicefvcGrad.H"

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

template<class Type>
Foam::tmp<Foam::deviceSurfaceField<Foam::scalar>>
Foam::deviceFilteredLinear3V<Type>::weights
(
    const deviceVolumeField<Type>& vf,
    const deviceSurfaceField<scalar>& CDweights,
    tmp<deviceSurfaceField<scalar>> tLimiter
) const
{
	NotImplemented;
	return tLimiter;
}

template<>
Foam::tmp<Foam::deviceSurfaceField<Foam::scalar>>
Foam::deviceFilteredLinear3V<Foam::vector>::weights
(
    const deviceVolumeField<vector>& vf,
    const deviceSurfaceField<scalar>& CDweights,
    tmp<deviceSurfaceField<scalar>> tLimiter
) const
{
    // Note that here the weights field is initialised as the limiter
    // from which the weight is calculated using the limiter value
    deviceSurfaceField<scalar>& Weights = tLimiter.ref();

    deviceField<scalar>& pWeights = Weights.internalField();
    const deviceField<scalar>& CDweightsInt = CDweights.internalField();
    const deviceField<scalar>& faceFluxInt = faceFlux_().internalField();

    for(label face=0; face<pWeights.size(); face++)
    {
        pWeights[face] =
            pWeights[face]*CDweightsInt[face]
          + (1.0 - pWeights[face])*((faceFluxInt[face] >= 0)? 1: 0);
    }

    deviceBoundaryField<scalar,GeometricBoundaryField<scalar,fvsPatchField,surfaceMesh>>&
	bWeights = Weights.boundaryField();

    for(label patchi=0; patchi<bWeights.numPatches(); patchi++)
    {
        deviceField<scalar>& pWeights = bWeights[patchi];

        const deviceField<scalar>& pCDweights = CDweights.boundaryField()[patchi];
        const deviceField<scalar>& pFaceFlux = faceFlux_().boundaryField()[patchi];

        for(label face=0; face<pWeights.size(); face++)
            {
                pWeights[face] =
                    pWeights[face]*pCDweights[face]
                    + (1.0 - pWeights[face])*((pFaceFlux[face] >= 0)? 1: 0);
            }
    }

    return tLimiter;
}

template<class Type>
void Foam::deviceFilteredLinear3V<Type>::calcLimiter
(
    const deviceVolumeField<Type>& vf,
    deviceSurfaceField<scalar>& tlimiterField
) const
{
NotImplemented;
}


template<>
void Foam::deviceFilteredLinear3V<Foam::vector>::calcLimiter
(
    const deviceVolumeField<vector>& vf,
    deviceSurfaceField<scalar>& tlimiterField
) const
{
    //typedef GeometricField<typename Limiter::phiType, fvPatchField, volMesh>
     //   VolFieldType;

    //typedef GeometricField<typename Limiter::gradPhiType, fvPatchField, volMesh>
    //    GradVolFieldType;

    typedef deviceVolumeField<vector> volFieldType;
    typedef deviceVolumeField<tensor> GradVolFieldType;

    const deviceMesh& mesh = vf.mesh();

    //tmp<VolFieldType> tlPhi = LimitFunc<Type>()(phi);
    //const VolFieldType& lPhi = tlPhi();

    tmp<GradVolFieldType> tgradc(devicefvc::grad(vf));
    const GradVolFieldType& gradc = tgradc();

    const deviceSurfaceField<scalar>& CDweights = vf.mesh().deviceSurfaceInterpolation::weights();
    const deviceSurfaceField<vector>& deltas = vf.mesh().deviceSurfaceInterpolation::delta();

    const deviceField<label>& owner = mesh.owner();
    const deviceField<label>& neighbour = mesh.neighbour();
    const deviceField<vector>& C = mesh.C().internalField();
    const deviceField<vector>& vfInt = vf.internalField();
    const deviceField<tensor>& gradcInt = gradc.internalField();
    deviceField<scalar>& pLim = tlimiterField.internalField();

    for(label face=0;face<pLim.size();face++)
    {
        label own = owner[face];
        label nei = neighbour[face];

        // Difference across face
        vector dfV = vfInt[nei] - vfInt[own];
        // Scalar difference across the face
        // in the direction in which the difference is largest
        scalar df = dfV & dfV;
        // Twice differences across face-neighbour cells
        // in the direction in which the face-difference is largest
        scalar dP = 2*(dfV & ((C[nei] - C[own]) & gradcInt[own]));
        scalar dN = 2*(dfV & ((C[nei] - C[own]) & gradcInt[nei]));
        // Calculate the limiter
        scalar limiter = 1 - k_*(dN - df)*(dP - df)/max(sqr(dN + dP), SMALL);

        // Limit the limiter between linear and upwind
        pLim[face] = (limiter < 0) ? 0 : (1 < limiter) ? 1 : limiter;
    }

    deviceBoundaryField<scalar,GeometricBoundaryField<scalar,fvsPatchField,surfaceMesh>>&
    bLim = tlimiterField.boundaryField();

    for(label patchi=0; patchi<bLim.numPatches(); patchi++)
    {
        deviceField<scalar>& pLim = bLim[patchi];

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

            for(label face=0;face<pLim.size();face++)
            {
                // Difference across face
                vector dfV = plPhiN[face] - plPhiP[face];
                // Scalar difference across the face
                // in the direction in which the difference is largest
                scalar df = dfV & dfV;
                // Twice differences across face-neighbour cells
                // in the direction in which the face-difference is largest
                scalar dP = 2*(dfV & (pd[face] & pGradcP[face]));
                scalar dN = 2*(dfV & (pd[face] & pGradcN[face]));
                // Calculate the limiter
                scalar limiter = 1 - k_*(dN - df)*(dP - df)/max(sqr(dN + dP), SMALL);

                // Limit the limiter between linear and upwind
                pLim[face] = (limiter < 0) ? 0 : (1 < limiter) ? 1 : limiter;
            }
        }
        else
        {
            pLim = 1.0;
        }
    }

    //tlimiterField.setOriented();
}

// ************************************************************************* //


template class Foam::deviceFilteredLinear3V<Foam::scalar>;
template class Foam::deviceFilteredLinear3V<Foam::vector>;
template class Foam::deviceFilteredLinear3V<Foam::tensor>;

//template void Foam::deviceFvMatrix<Foam::vector>::addBoundaryDiag
//(
//    deviceField<scalar>& diag,
//    const direction cmpt
//) const;

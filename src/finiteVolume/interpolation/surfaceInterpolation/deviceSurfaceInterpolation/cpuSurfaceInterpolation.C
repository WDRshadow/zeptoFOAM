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


// ************************************************************************* //

#include "deviceSurfaceInterpolation.H"
#include "deviceMesh.H"
#include "deviceVolumeField.H"
#include "deviceSurfaceField.H"
#include "deviceField.H"
#include "kernels.H"
#include <cstdio>
#include <cmath>

// * * * * * * * * * * * * * * * Member Functions  * * * * * * * * * * * * * //

template <template<class> class deviceField>
const Foam::deviceSurfaceField<deviceField, Foam::scalar>& Foam::deviceSurfaceInterpolation<deviceField>::weights() const
{
    if (!weights_)
    {
        surfaceScalarField weightsOr(this->mesh_.openFoamMesh().weights());
        this->weights_.reset
        (
            new deviceSurfaceField<deviceField, Foam::scalar>
            (
                "weights",
                this->mesh_,
                weightsOr
            )
        );
        //this->weights_.reset
        //(
        //    new deviceSurfaceField<deviceField, Foam::scalar>
        //    (
        //        "weights",
        //        this->mesh_
        //    )
        //);

        //const int* owner = this->mesh_.owner().cdata();
        //const int* neighbour = this->mesh_.neighbour().cdata();
        //const double* C = reinterpret_cast<const double*>(this->mesh_.C().internalField().cdata());
        //const double* Cf = reinterpret_cast<const double*>(this->mesh_.Cf().internalField().cdata());
        //const double* Sf = reinterpret_cast<const double*>(this->mesh_.Sf().internalField().cdata());
        //double* w = this->weights_.ref().internalField().data();
        //// Computation
        //for (int facei = 0; facei < this->mesh_.nInternalFaces(); ++facei)
        //{
        //    // Extract indices
        //    int own = owner[facei];
        //    int nei = neighbour[facei];

        //    double SfdOwn  = Sf[3*facei + 0] * (Cf[3*facei + 0] - C[3*own + 0]);
        //        SfdOwn += Sf[3*facei + 1] * (Cf[3*facei + 1] - C[3*own + 1]);
        //        SfdOwn += Sf[3*facei + 2] * (Cf[3*facei + 2] - C[3*own + 2]);
        //    double SfdNei  = Sf[3*facei + 0] * (C[3*nei + 0] - Cf[3*facei + 0]);
        //        SfdNei += Sf[3*facei + 1] * (C[3*nei + 1] - Cf[3*facei + 1]);
        //        SfdNei += Sf[3*facei + 2] * (C[3*nei + 2] - Cf[3*facei + 2]);
        //    SfdOwn = std::abs(SfdOwn);
        //    SfdNei = std::abs(SfdNei);
        //    if (std::abs(SfdOwn + SfdNei) > 1.0e-12)
        //    {
        //        w[facei] = SfdNei/(SfdOwn + SfdNei);
        //    }
        //    else
        //    {
        //        w[facei] = 0.5;
        //    }
        //}

        //label numPatches = this->mesh_.boundaryMesh().size();
        //for (label patchi = 0; patchi<numPatches; ++patchi)
        //{
        //    scalar one(1.0);
        //    this->weights_.ref().boundaryField()[patchi] = one;
        //}
    }

    return weights_();
}

template <template<class> class deviceField>
const Foam::deviceSurfaceField<deviceField, Foam::scalar>& Foam::deviceSurfaceInterpolation<deviceField>::deltaCoeffs() const
{
    if (!deltaCoeffs_)
    {
        surfaceScalarField deltaC(this->mesh_.openFoamMesh().deltaCoeffs());
        this->deltaCoeffs_.reset
        (
            new deviceSurfaceField<deviceField, Foam::scalar>
            (
                "deltaCoeffs",
                this->mesh_,
                deltaC
            )
        );

        //this->deltaCoeffs_.reset
        //(
        //    new deviceSurfaceField<deviceField, Foam::scalar>
        //    (
        //        "deltaCoeffs",
        //        this->mesh_
        //    )
        //);

        //const double* ccDists = this->mesh_.cellCentreDist().cdata();
        //double* deltaCoeffs = this->deltaCoeffs_.ref().internalField().data();
        //// Computation
        //for (int facei = 0; facei < this->mesh_.nInternalFaces(); ++facei)
        //{
        //    deltaCoeffs[facei] = 1.0/ccDists[facei];
        //}

        //label numPatches = this->mesh_.boundaryMesh().size();
        //for (label patchi = 0; patchi < numPatches; ++patchi)
        //{
        //    const int beginFace = this->mesh_.boundaryMesh()[patchi].begin();
        //    const int endFace = this->mesh_.boundaryMesh()[patchi].end();
        //    const double* cfDists = this->mesh_.ownerFaceDist().boundaryField()[patchi].cdata();
        //    double* deltaCoeffs = this->deltaCoeffs_.ref().boundaryField()[patchi].data();
        //    // Computation
        //    for (int facei = beginFace; facei < endFace; ++facei)
        //    {
        //        int iLocFace = facei - beginFace;
        //        deltaCoeffs[iLocFace] = 1.0/cfDists[facei];
        //    }
        //}
    }

    return deltaCoeffs_();
}

template <template<class> class deviceField>
const Foam::deviceSurfaceField<deviceField, Foam::scalar>& Foam::deviceSurfaceInterpolation<deviceField>::nonOrthoDeltaCoeffs() const
{
    if (!nonOrthoDeltaCoeffs_)
    {
        surfaceScalarField noDeltaC(this->mesh_.openFoamMesh().nonOrthDeltaCoeffs());
        this->nonOrthoDeltaCoeffs_.reset
        (
            new deviceSurfaceField<deviceField, Foam::scalar>
            (
                "nonOrthoDeltaCoeffs",
                this->mesh_,
                noDeltaC
            )
        );


    //if (!nonOrthoDeltaCoeffs_)
    //{
    //    this->nonOrthoDeltaCoeffs_.reset
    //    (
    //        new deviceSurfaceField<deviceField, Foam::scalar>
    //        (
    //            "nonOrthoDeltaCoeffs",
    //            this->mesh_
    //        )
    //    );

    //    const int* owners = this->mesh_.owner().cdata();
    //    const int* neighs = this->mesh_.neighbour().cdata();
    //    const double* C = reinterpret_cast<const double *>(this->mesh_.C().internalField().cdata());
    //    const double* Sf = reinterpret_cast<const double *>(this->mesh_.Sf().internalField().cdata());
    //    const double* magSf = this->mesh_.magSf().internalField().cdata();
    //    double* nonOrthoDeltaCoeffs = this->nonOrthoDeltaCoeffs_.ref().internalField().data();
    //    // Computation
    //    for (int facei = 0; facei < this->mesh_.nInternalFaces(); ++facei)
    //    {
    //        // Extract indices
    //        int own = owners[facei];
    //        int nei = neighs[facei];

    //        double delta;
    //        double magDelta = 0;
    //        double unitSf;
    //        double unitSfDelta = 0;

    //        for(int i=0; i<3; ++i)
    //        {
    //            delta = C[nei*3 + i] - C[own*3 + i];
    //            magDelta += delta * delta;
    //            unitSf = Sf[facei*3 + i]/magSf[facei];
    //            unitSfDelta += delta * unitSf;
    //        }

    //        magDelta = sqrt(magDelta);
    //        nonOrthoDeltaCoeffs[facei] = 1.0/fmax(unitSfDelta, 0.05*magDelta);
    //    }

    //    label numPatches = this->mesh_.boundaryMesh().size();
    //    for (label patchi = 0; patchi < numPatches; ++patchi)
    //    {
    //        const int beginFace = this->mesh_.boundaryMesh()[patchi].begin();
    //        const int endFace = this->mesh_.boundaryMesh()[patchi].end();
    //        const int* owners = this->mesh_.owner().cdata();
    //        const double* C = reinterpret_cast<const double *>(this->mesh_.C().internalField().cdata());
    //        const double* Cf = reinterpret_cast<const double *>(this->mesh_.Cf().boundaryField()[patchi].cdata());
    //        const double* Sf = reinterpret_cast<const double *>(this->mesh_.Sf().boundaryField()[patchi].cdata());
    //        const double* magSf = this->mesh_.magSf().boundaryField()[patchi].cdata();
    //        double* nonOrthoDeltaCoeffs = this->nonOrthoDeltaCoeffs_.ref().boundaryField()[patchi].data();
    //        // Computation
    //        for (int facei = beginFace; facei < endFace; ++facei)
    //        {
    //            int iLocFace = facei - beginFace;
    //            // Extract indices
    //            int own = owners[facei];

    //            double delta;
    //            double magDelta = 0;
    //            double unitSf;
    //            double unitSfDelta = 0;

    //            for(int i=0; i<3; ++i)
    //            {
    //                delta = Cf[iLocFace*3+i] - C[own*3+i];
    //                magDelta += delta * delta;
    //                unitSf = Sf[iLocFace*3+i]/magSf[facei];
    //                unitSfDelta += delta * unitSf;
    //            }

    //            magDelta = sqrt(magDelta);
    //            nonOrthoDeltaCoeffs[iLocFace] = 1.0 / fmax(unitSfDelta, 0.05*magDelta);
    //        }
    //    }

    }
    return nonOrthoDeltaCoeffs_();
}

template <template<class> class deviceField>
const Foam::deviceSurfaceField<deviceField, Foam::vector>&
Foam::deviceSurfaceInterpolation<deviceField>::nonOrthCorrectionVectors() const
{
    if (!nonOrthCorrectionVectors_)
    {
        surfaceVectorField noCorrV(this->mesh_.openFoamMesh().nonOrthCorrectionVectors());
        this->nonOrthCorrectionVectors_.reset
        (
            new deviceSurfaceField<deviceField, Foam::vector>
            (
                "nonOrthCorrectionVectors",
                this->mesh_,
                noCorrV
            )
        );
        //this->nonOrthCorrectionVectors_.reset
        //(
        //    new deviceSurfaceField<deviceField, Foam::vector>
        //    (
        //        "nonOrthoDeltaCoeffs",
        //        this->mesh_
        //    )
        //);

        //auto& corrVecs = nonOrthCorrectionVectors_().internalField();
        //// corrVecs.setOriented();

        //// Set local references to mesh data
        //const deviceField<vector>& C = this->mesh_.C().internalField();
        //const deviceField<label>& owner = this->mesh_.owner();
        //const deviceField<label>& neighbour = this->mesh_.neighbour();
        //const deviceField<vector>& Sf = this->mesh_.Sf().internalField();
        //const deviceField<scalar>& magSf = this->mesh_.magSf().internalField();
        //tmp<deviceSurfaceField<deviceField, Foam::scalar>> tNonOrthoDeltaCoeffs(this->nonOrthoDeltaCoeffs());
        //const deviceField<Foam::scalar>& NonOrthoDeltaCoeffs = tNonOrthoDeltaCoeffs().internalField();

        //for (label facei = 0; facei < this->mesh_.nInternalFaces(); ++facei)
        //{
        //    vector unitArea(Sf[facei]/magSf[facei]);
        //    vector delta(C[neighbour[facei]] - C[owner[facei]]);

        //    corrVecs[facei] = unitArea - delta*NonOrthoDeltaCoeffs[facei];
        //}

        //// Boundary correction vectors set to zero for boundary patches
        //// and calculated consistently with internal corrections for
        //// coupled patches

        //auto& corrVecsBf = nonOrthCorrectionVectors_().boundaryField();

        //label numPatches = this->mesh_.boundaryMesh().size();
        //for (label patchi = 0; patchi < numPatches; ++patchi)
        //{
        //    devicePatchField<deviceField, vector>& patchCorrVecs = corrVecsBf[patchi];

        //    const devicePatch& p = patchCorrVecs.patch();

        //    if (!patchCorrVecs.coupled())
        //    {
        //        patchCorrVecs = Zero;
        //    }
        //    else
        //    {
        //        // TODO: coupled patches implementation
        //        patchCorrVecs = Zero;
        //        NotImplemented;
        //    }

        //    // Optionally correct
        //    p.makeNonOrthoCorrVectors<deviceField>(patchCorrVecs);
        //}
    }

    return nonOrthCorrectionVectors_();
}



// * * * * * * * * * * * * * Explicit instantiations  * * * * * * * * * * * //

template const Foam::deviceSurfaceField<Foam::cpuField, Foam::scalar>& Foam::deviceSurfaceInterpolation<Foam::cpuField>::weights() const;
template const Foam::deviceSurfaceField<Foam::cpuField, Foam::scalar>& Foam::deviceSurfaceInterpolation<Foam::cpuField>::deltaCoeffs() const;
template const Foam::deviceSurfaceField<Foam::cpuField, Foam::scalar>& Foam::deviceSurfaceInterpolation<Foam::cpuField>::nonOrthoDeltaCoeffs() const;
template const Foam::deviceSurfaceField<Foam::cpuField, Foam::vector>& Foam::deviceSurfaceInterpolation<Foam::cpuField>::nonOrthCorrectionVectors() const;

// ************************************************************************* //

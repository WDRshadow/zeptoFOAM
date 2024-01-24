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
#include "deviceSurfaceField.H"
#include "cpuField.H"
#include "kernels.H"
#include <cstdio>
#include <cmath>

// * * * * * * * * * * * * * * * * CPU Kernels  * * * * * * * * * * * * * * * //

inline void computeWeightsInternal
(
    const int            nInternalFaces,
    const int    * const owner,
    const int    * const neighbour,
    const double * const C,
    const double * const Cf,
    const double * const Sf,
          double * const w
)
{
    // Computation
    for (int facei = 0; facei < nInternalFaces; ++facei)
    {
        // Extract indices
        int own = owner[facei];
        int nei = neighbour[facei];

        double SfdOwn  = Sf[3*facei + 0] * (Cf[3*facei + 0] - C[3*own + 0]);
               SfdOwn += Sf[3*facei + 1] * (Cf[3*facei + 1] - C[3*own + 1]);
               SfdOwn += Sf[3*facei + 2] * (Cf[3*facei + 2] - C[3*own + 2]);
        double SfdNei  = Sf[3*facei + 0] * (C[3*nei + 0] - Cf[3*facei + 0]);
               SfdNei += Sf[3*facei + 1] * (C[3*nei + 1] - Cf[3*facei + 1]);
               SfdNei += Sf[3*facei + 2] * (C[3*nei + 2] - Cf[3*facei + 2]);
        SfdOwn = std::abs(SfdOwn);
        SfdNei = std::abs(SfdNei);
        if (std::abs(SfdOwn + SfdNei) > 1.0e-12)
        {
            w[facei] = SfdNei/(SfdOwn + SfdNei);
        }
        else
        {
            w[facei] = 0.5;
        }
    }
    return;
}

inline void computeDeltaCoeffsInternal
(
    const int            nInternalFaces,
    const double * const ccDists,
          double * const deltaCoeffs
)
{
    // Computation
    for (int facei = 0; facei < nInternalFaces; ++facei)
    {
        deltaCoeffs[facei] = 1.0/ccDists[facei];
    }
    return;
}

inline void computeDeltaCoeffsBoundary
(
    const int            beginFace,
    const int            endFace,
    const double * const cfDists,
          double * const deltaCoeffs
)
{
    // Computation
    for (int facei = beginFace; facei < endFace; ++facei)
    {
        int iLocFace = facei - beginFace;
        deltaCoeffs[iLocFace] = 1.0/cfDists[facei];
    }
    return;
}

inline void computeNonOrthoDeltaCoeffsInternal
(
    const int            nInternalFaces,
    const int * const owners,
    const int * const neighs,
    const double * const C,
    const double * const Sf,
    const double * const magSf,
          double * const nonOrthoDeltaCoeffs
)
{
    // Computation
    for (int facei = 0; facei < nInternalFaces; ++facei)
    {
        // Extract indices
        int own = owners[facei];
        int nei = neighs[facei];

        double delta;
        double magDelta = 0;
        double unitSf;
        double unitSfDelta = 0;

        for(int i=0; i<3; ++i)
        {
            delta = C[nei*3 + i] - C[own*3 + i];
            magDelta += delta * delta;
            unitSf = Sf[facei*3 + i]/magSf[facei];
            unitSfDelta += delta * unitSf;
        }

        magDelta = sqrt(magDelta);
        nonOrthoDeltaCoeffs[facei] = 1.0/fmax(unitSfDelta, 0.05*magDelta);
    }
    return;
}

inline void computeNonOrthoDeltaCoeffsBoundary
(
    const int            beginFace,
    const int            endFace,
    const int * const owners,
    const double * const C,
    const double * const Cf,
    const double * const Sf,
    const double * const magSf,
          double * const nonOrthoDeltaCoeffs
)
{
    // Computation
    for (int facei = beginFace; facei < endFace; ++facei)
    {
        int iLocFace = facei - beginFace;
        // Extract indices
        int own = owners[facei];

        double delta;
        double magDelta = 0;
        double unitSf;
        double unitSfDelta = 0;

        for(int i=0; i<3; ++i)
        {
            delta = Cf[facei*3+i] - C[own*3+i];
            magDelta += delta * delta;
            unitSf = Sf[facei*3+i]/magSf[facei];
            unitSfDelta += delta * unitSf;
        }

        magDelta = sqrt(magDelta);
        nonOrthoDeltaCoeffs[iLocFace] = 1.0 / fmax(unitSfDelta, 0.05*magDelta);
    }
    return;
}
// * * * * * * * * * * * * * * * Member Functions  * * * * * * * * * * * * * //

template <template<class> class deviceField>
const Foam::deviceSurfaceField<deviceField, Foam::scalar>& Foam::deviceSurfaceInterpolation<deviceField>::weights() const
{
    if (!weights_)
    {
        this->weights_.reset
        (
            new deviceSurfaceField<deviceField, Foam::scalar>
            (
                "weights",
                this->mesh_
            )
        );

        computeWeightsInternal
        (
            this->mesh_.nInternalFaces(),
            this->mesh_.owner().cdata(),
            this->mesh_.neighbour().cdata(),
            reinterpret_cast<const double*>(this->mesh_.C().cdata()),
            reinterpret_cast<const double*>(this->mesh_.Cf().cdata()),
            reinterpret_cast<const double*>(this->mesh_.Sf().cdata()),
            this->weights_.ref().internalField().data()
        );

        label numPatches = this->mesh_.boundaryMesh().size();
        for (label patchi = 0; patchi<numPatches; ++patchi)
        {
            scalar one(1.0);
            this->weights_.ref().boundaryField()[patchi] = one;
        }
        deviceSynchronize();
    }

    return weights_();
}

template <template<class> class deviceField>
const Foam::deviceSurfaceField<deviceField, Foam::scalar>& Foam::deviceSurfaceInterpolation<deviceField>::deltaCoeffs() const
{
    if (!deltaCoeffs_)
    {
        this->deltaCoeffs_.reset
        (
            new deviceSurfaceField<deviceField, Foam::scalar>
            (
                "deltaCoeffs",
                this->mesh_
            )
        );
        computeDeltaCoeffsInternal
        (
            this->mesh_.nInternalFaces(),
            this->mesh_.cellCentreDist().cdata(),
            this->deltaCoeffs_.ref().internalField().data()
        );

        label numPatches = this->mesh_.boundaryMesh().size();
        for (label patchi = 0; patchi < numPatches; ++patchi)
        {
            computeDeltaCoeffsBoundary
            (
                this->mesh_.boundaryMesh()[patchi].begin(),
                this->mesh_.boundaryMesh()[patchi].end(),
                this->mesh_.ownerFaceDist().cdata(),
                this->deltaCoeffs_.ref().boundaryField()[patchi].data()
            );
        }
        deviceSynchronize();
    }

    return deltaCoeffs_();
}

template <template<class> class deviceField>
const Foam::deviceSurfaceField<deviceField, Foam::scalar>& Foam::deviceSurfaceInterpolation<deviceField>::nonOrthoDeltaCoeffs() const
{
    if (!nonOrthoDeltaCoeffs_)
    {
        this->nonOrthoDeltaCoeffs_.reset
        (
            new deviceSurfaceField<deviceField, Foam::scalar>
            (
                "nonOrthoDeltaCoeffs",
                this->mesh_
            )
        );

        computeNonOrthoDeltaCoeffsInternal
        (
            this->mesh_.nInternalFaces(),
            this->mesh_.owner().cdata(),
            this->mesh_.neighbour().cdata(),
            reinterpret_cast<const double *>(this->mesh_.C().cdata()),
            reinterpret_cast<const double *>(this->mesh_.Sf().cdata()),
            this->mesh_.magSf().cdata(),
            this->nonOrthoDeltaCoeffs_.ref().internalField().data()
        );

        label numPatches = this->mesh_.boundaryMesh().size();
        for (label patchi = 0; patchi < numPatches; ++patchi)
        {
            computeNonOrthoDeltaCoeffsBoundary
            (
                this->mesh_.boundaryMesh()[patchi].begin(),
                this->mesh_.boundaryMesh()[patchi].end(),
                this->mesh_.owner().cdata(),
                reinterpret_cast<const double *>(this->mesh_.C().cdata()),
                reinterpret_cast<const double *>(this->mesh_.Cf().cdata()),
                reinterpret_cast<const double *>(this->mesh_.Sf().cdata()),
                this->mesh_.magSf().cdata(),
                this->nonOrthoDeltaCoeffs_.ref().boundaryField()[patchi].data()
            );
        }
        deviceSynchronize();

    }
    return nonOrthoDeltaCoeffs_();
}

// * * * * * * * * * * * * * Explicit instantiations  * * * * * * * * * * * //

template const Foam::deviceSurfaceField<Foam::cpuField, Foam::scalar>& Foam::deviceSurfaceInterpolation<Foam::cpuField>::weights() const;
template const Foam::deviceSurfaceField<Foam::cpuField, Foam::scalar>& Foam::deviceSurfaceInterpolation<Foam::cpuField>::deltaCoeffs() const;
template const Foam::deviceSurfaceField<Foam::cpuField, Foam::scalar>& Foam::deviceSurfaceInterpolation<Foam::cpuField>::nonOrthoDeltaCoeffs() const;

// ************************************************************************* //

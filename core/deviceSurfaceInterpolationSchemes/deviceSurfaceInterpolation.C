/*---------------------------------------------------------------------------*\
  =========                 |
  \\      /  F ield         | OpenFOAM: The Open Source CFD Toolbox
   \\    /   O peration     |
    \\  /    A nd           | www.openfoam.com
     \\/     M anipulation  |
-------------------------------------------------------------------------------
    Copyright (C) 2011-2016 OpenFOAM Foundation
    Copyright (C) 2017-2022 OpenCFD Ltd.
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
    Cell to face interpolation scheme. Included in fvMesh.

\*---------------------------------------------------------------------------*/

#include "deviceSurfaceInterpolation.H"
#include "deviceMesh.H"
#include "deviceSurfaceField.H"
#ifdef have_cuda
#include "cudaField.H"
#include "cudaSurfaceInterpolationSchemes.cuh"
#else
#include "cpuField.H"
#include "cpuSurfaceInterpolationSchemes.H"
#endif
#include "kernels.H"
// * * * * * * * * * * * * * * * * Constructors * * * * * * * * * * * * * * //

template <template<class> class deviceField>
Foam::deviceSurfaceInterpolation<deviceField>::deviceSurfaceInterpolation(const deviceMesh<deviceField>& mesh)
:
    mesh_(mesh),
    weights_(nullptr),
    deltaCoeffs_(nullptr)
{}


// * * * * * * * * * * * * * * * * Destructor * * * * * * * * * * * * * * * //

template <template<class> class deviceField>
Foam::deviceSurfaceInterpolation<deviceField>::~deviceSurfaceInterpolation()
{}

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

        kernels::computeWeightsInternal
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
        kernels::computeDeltaCoeffsInternal
        (
            this->mesh_.nInternalFaces(),
            this->mesh_.cellCentreDist().cdata(),
            this->deltaCoeffs_.ref().internalField().data()
        );

        label numPatches = this->mesh_.boundaryMesh().size();
        for (label patchi = 0; patchi < numPatches; ++patchi)
        {
            kernels::computeDeltaCoeffsBoundary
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

        kernels::computeNonOrthoDeltaCoeffsInternal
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
            kernels::computeNonOrthoDeltaCoeffsBoundary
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

#ifdef have_cuda
template class Foam::deviceSurfaceInterpolation<Foam::cudaField>;
#else
template class Foam::deviceSurfaceInterpolation<Foam::cpuField>;
#endif


// ************************************************************************* //

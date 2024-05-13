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
#include "deviceGeometricField.H"
#include "deviceField.H"

// * * * * * * * * * * * * * * * * Constructors * * * * * * * * * * * * * * //

Foam::deviceSurfaceInterpolation::deviceSurfaceInterpolation(const deviceMesh& mesh)
:
    mesh_(mesh),
    weights_(nullptr),
    deltaCoeffs_(nullptr)
{}


// * * * * * * * * * * * * * * * * Destructor * * * * * * * * * * * * * * * //

Foam::deviceSurfaceInterpolation::~deviceSurfaceInterpolation()
{}

// * * * * * * * * * * * * * * * Member Functions  * * * * * * * * * * * * * //

const Foam::deviceGeometricField<Foam::scalar, Foam::fvsPatchField, Foam::surfaceMesh>&
Foam::deviceSurfaceInterpolation::weights() const
{
    if (!weights_)
    {
        surfaceScalarField weightsOr(this->mesh_.openFoamMesh().weights());
        this->weights_.reset
        (
            new deviceGeometricField<Foam::scalar, fvsPatchField, surfaceMesh>
            (
                "weights",
                this->mesh_,
                weightsOr
            )
        );
    }

    return weights_();
}

const Foam::deviceGeometricField<Foam::scalar, Foam::fvsPatchField, Foam::surfaceMesh>&
Foam::deviceSurfaceInterpolation::deltaCoeffs() const
{
    if (!deltaCoeffs_)
    {
        surfaceScalarField deltaC(this->mesh_.openFoamMesh().deltaCoeffs());
        this->deltaCoeffs_.reset
        (
            new deviceGeometricField<Foam::scalar, fvsPatchField, surfaceMesh>
            (
                "deltaCoeffs",
                this->mesh_,
                deltaC
            )
        );
    }

    return deltaCoeffs_();
}

const Foam::deviceGeometricField<Foam::scalar, Foam::fvsPatchField, Foam::surfaceMesh>&
Foam::deviceSurfaceInterpolation::nonOrthoDeltaCoeffs() const
{
    if (!nonOrthoDeltaCoeffs_)
    {
        surfaceScalarField noDeltaC(this->mesh_.openFoamMesh().nonOrthDeltaCoeffs());
        this->nonOrthoDeltaCoeffs_.reset
        (
            new deviceGeometricField<Foam::scalar, fvsPatchField, surfaceMesh>
            (
                "nonOrthoDeltaCoeffs",
                this->mesh_,
                noDeltaC
            )
        );
    }

    return nonOrthoDeltaCoeffs_();
}

const Foam::deviceGeometricField<Foam::vector, Foam::fvsPatchField, Foam::surfaceMesh>&
Foam::deviceSurfaceInterpolation::nonOrthCorrectionVectors() const
{
    if (!nonOrthCorrectionVectors_)
    {
        surfaceVectorField noCorrV(this->mesh_.openFoamMesh().nonOrthCorrectionVectors());
        this->nonOrthCorrectionVectors_.reset
        (
            new deviceGeometricField<Foam::vector, fvsPatchField, surfaceMesh>
            (
                "nonOrthCorrectionVectors",
                this->mesh_,
                noCorrV
            )
        );
    }

    return nonOrthCorrectionVectors_();
}

const Foam::deviceGeometricField<Foam::vector, Foam::fvsPatchField, Foam::surfaceMesh>&
Foam::deviceSurfaceInterpolation::delta() const
{
    if (!delta_)
    {
        surfaceVectorField deltaOr(this->mesh_.openFoamMesh().delta());
        this->delta_.reset
        (
            new deviceGeometricField<Foam::vector, fvsPatchField, surfaceMesh>
            (
                "delta",
                this->mesh_,
                deltaOr
            )
        );
    }

    return delta_();
}

// * * * * * * * * * * * * * Explicit instantiations  * * * * * * * * * * * //

// ************************************************************************* //

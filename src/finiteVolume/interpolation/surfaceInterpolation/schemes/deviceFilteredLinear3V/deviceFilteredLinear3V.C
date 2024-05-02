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

// ************************************************************************* //



/*---------------------------------------------------------------------------*\
  =========                 |
  \\      /  F ield         | OpenFOAM: The Open Source CFD Toolbox
   \\    /   O peration     |
    \\  /    A nd           | www.openfoam.com
     \\/     M anipulation  |
-------------------------------------------------------------------------------
    Copyright (C) 2011-2016 OpenFOAM Foundation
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

Class
    Foam::deviceLinear

Group
    grpFvdeviceSurfaceInterpolationSchemes

Description
    Central-differencing interpolation scheme class on device

SourceFiles
    deviceLinear.C

\*---------------------------------------------------------------------------*/

#ifndef deviceLinear_H
#define deviceLinear_H

#include "deviceSurfaceInterpolationScheme.H"
#include "volFields.H"

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

namespace Foam
{

/*---------------------------------------------------------------------------*\
                           Class deviceLinear Declaration
\*---------------------------------------------------------------------------*/

template<template<class> class deviceField, class Type>
class deviceLinear
:
    public deviceSurfaceInterpolationScheme<deviceField, Type>
{
    // Private Member Functions

        //- No copy assignment
        void operator=(const deviceLinear&) = delete;


public:

    //- Runtime type information
    TypeName("linear");


    // Constructors

        //- Construct from mesh
        deviceLinear(const fvMesh& mesh)
        :
            deviceSurfaceInterpolationScheme<deviceField, Type>(mesh)
        {
        }

        //- Construct from Istream
        deviceLinear(const fvMesh& mesh, Istream&)
        :
            deviceSurfaceInterpolationScheme<deviceField, Type>(mesh)
        {
        }

        //- Construct from faceFlux and Istream
        deviceLinear
        (
            const fvMesh& mesh,
            const deviceSurfaceField<deviceField, scalar>&,
            Istream&
        )
        :
            deviceSurfaceInterpolationScheme<deviceField, Type>(mesh)
        {}


    // Member Functions

        //- Return the interpolation weighting factors
        const deviceSurfaceField<deviceField, scalar>& weights
        (
            const deviceVolumeField<deviceField, Type>& vf
        ) const
        {
            return vf.mesh().deviceSurfaceInterpolation<deviceField>::weights();
        }
};


/*template<class Type>
tmp<GeometricField<Type, fvsPatchField, surfaceMesh>>
linearInterpolate(const GeometricField<Type, fvPatchField, volMesh>& vf)
{
    return surfaceInterpolationScheme<Type>::interpolate
    (
        vf,
        vf.mesh().surfaceInterpolation::weights()
    );
}


template<class Type>
tmp<GeometricField<Type, fvsPatchField, surfaceMesh>>
linearInterpolate(const tmp<GeometricField<Type, fvPatchField, volMesh>>& tvf)
{
    tmp<GeometricField<Type, fvsPatchField, surfaceMesh>> tinterp =
        linearInterpolate(tvf());
    tvf.clear();
    return tinterp;
}*/


// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

} // End namespace Foam

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

#endif

// ************************************************************************* //

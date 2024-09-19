/*---------------------------------------------------------------------------*\
-------------------------------------------------------------------------------
    Copyright (C) 2023-2024 CINECA
    Copyright (C) 2013-2017 OpenFOAM Foundation
-------------------------------------------------------------------------------
License
    This file is part of zeptoFOAM.

    zeptoFOAM is free software: you can redistribute it and/or modify
    it under the terms of the GNU General Public License as published by
    the Free Software Foundation, either version 3 of the License, or
    (at your option) any later version.

    zeptoFOAM is distributed in the hope that it will be useful, but
    WITHOUT ANY WARRANTY; without even the implied warranty of MERCHANTABILITY
    or FITNESS FOR A PARTICULAR PURPOSE.  See the GNU General Public License
    for more details.

    You should have received a copy of the GNU General Public License
    along with zeptoFOAM.
    If not, see <http://www.gnu.org/licenses/>.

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

template<class Type>
class deviceLinear
:
    public deviceSurfaceInterpolationScheme<Type>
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
            deviceSurfaceInterpolationScheme<Type>(mesh)
        {
        }

        //- Construct from Istream
        deviceLinear(const fvMesh& mesh, Istream&)
        :
            deviceSurfaceInterpolationScheme<Type>(mesh)
        {
        }

        //- Construct from faceFlux and Istream
        deviceLinear
        (
            const fvMesh& mesh,
            const deviceSurfaceScalarField&,
            Istream&
        )
        :
            deviceSurfaceInterpolationScheme<Type>(mesh)
        {}


    // Member Functions

        //- Return the interpolation weighting factors
        tmp<deviceSurfaceScalarField> weights
        (
            const deviceGeometricField<Type, fvPatchField, volMesh>& vf
        ) const
        {
            return vf.mesh().deviceSurfaceInterpolation::weights();
        }
};


template<class Type>
tmp<deviceGeometricField<Type, fvsPatchField, surfaceMesh>>
linearInterpolate(const deviceGeometricField<Type, fvPatchField, volMesh>& vf)
{
    return deviceSurfaceInterpolationScheme<Type>::interpolate
    (
        vf,
        vf.mesh().deviceSurfaceInterpolation::weights()
    );
}


template<class Type>
tmp<deviceGeometricField<Type, fvsPatchField, surfaceMesh>>
linearInterpolate(const tmp<deviceGeometricField<Type, fvPatchField, volMesh>>& tvf)
{
    tmp<deviceGeometricField<Type, fvsPatchField, surfaceMesh>> tinterp =
        linearInterpolate(tvf());
    tvf.clear();
    return tinterp;
}


// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

} // End namespace Foam

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

#endif

// ************************************************************************* //

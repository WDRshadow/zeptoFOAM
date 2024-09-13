/*---------------------------------------------------------------------------*\
-------------------------------------------------------------------------------
    Copyright (C) 2023-2024 CINECA
    Copyright (C) 2011-2016 OpenFOAM Foundation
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
    Foam::deviceUpwind

Group
    grpFvLimitedSurfaceInterpolationSchemes

Description
    Upwind differencing scheme class.

SourceFiles
    deviceUpwind.C

\*---------------------------------------------------------------------------*/

#ifndef deviceUpwind_H
#define deviceUpwind_H

#include "deviceLimitedSurfaceInterpolationScheme.H"
#include "deviceGeometricField.H"
#include "deviceGeometricScalarField.H"

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

namespace Foam
{

/*---------------------------------------------------------------------------*\
                           Class deviceUpwind Declaration
\*---------------------------------------------------------------------------*/

template<class Type>
class deviceUpwind
:
    public deviceLimitedSurfaceInterpolationScheme<Type>
{
    // Private Member Functions

        //- No copy assignment
        void operator=(const deviceUpwind&) = delete;


public:

    //- Runtime type information
    TypeName("upwind");


    // Constructors

        //- Construct from faceFlux
        deviceUpwind
        (
            const fvMesh& mesh,
            const deviceSurfaceScalarField& faceFlux
        )
        :
            deviceLimitedSurfaceInterpolationScheme<Type>(mesh, faceFlux)
        {}

        //- Construct from Istream.
        //  The name of the flux field is read from the Istream and looked-up
        //  from the mesh objectRegistry
        deviceUpwind
        (
            const fvMesh& mesh,
            Istream& is
        )
        :
            deviceLimitedSurfaceInterpolationScheme<Type>(mesh, is)
        {}

        //- Construct from faceFlux and Istream
        deviceUpwind
        (
            const fvMesh& mesh,
            const deviceSurfaceScalarField& faceFlux,
            Istream&
        )
        :
            deviceLimitedSurfaceInterpolationScheme<Type>(mesh, faceFlux)
        {}


    // Member Functions

        //- Return the interpolation limiter
        virtual tmp<deviceSurfaceScalarField> limiter
        (
            const deviceGeometricField<Type, fvPatchField, volMesh>& vf
        ) const
        {
           tmp<deviceSurfaceScalarField> tsf
           (
               new deviceSurfaceScalarField
               (
                   "limiter",
                   vf.mesh()
               )
           );
           return tsf;
        }

        //- Return the interpolation weighting factors
        tmp<deviceSurfaceScalarField> weights() const
        {
            return pos0(this->faceFlux_);
        }

        //- Return the interpolation weighting factors
        virtual tmp<deviceSurfaceScalarField> weights
        (
            const deviceGeometricField<Type, fvPatchField, volMesh>& vf
        ) const
        {
            return weights();
        }
};


// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

} // End namespace Foam

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

#endif

// ************************************************************************* //

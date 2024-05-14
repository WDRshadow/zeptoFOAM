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

#ifndef deviceFilteredLinear3V_H
#define deviceFilteredLinear3V_H

#include "deviceSurfaceInterpolationScheme.H"
#include "deviceMesh.H"
#include "volFields.H"
#include "deviceFilteredLinear3VExecutor.H"

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

namespace Foam
{

/*---------------------------------------------------------------------------*\
                           Class deviceLinear Declaration
\*---------------------------------------------------------------------------*/

template<class Type>
class deviceFilteredLinear3V
:
    public deviceSurfaceInterpolationScheme<Type>
{
    // Executor associated with deviceFilteredLinear3V. (CPU, GPU, openMP, etc.)
    static deviceFilteredLinear3VExecutor exec_;

    // Scaling coefficient for the gradient ratio,
    // 0 = linear
    // 1 = fully limited
    scalar k_;
    const tmp<deviceSurfaceScalarField> faceFlux_;
    // Private Member Functions

        //- No copy assignment
        void operator=(const deviceFilteredLinear3V&) = delete;

        //- Calculate the limiter
        void calcLimiter
        (
            const deviceGeometricField<Type, fvPatchField, volMesh>& vf,
            deviceSurfaceScalarField& limiterField
        ) const;

public:

    //- Runtime type information
    TypeName("filteredLinear3V");


    // Constructors

        ////- Construct from mesh
        //deviceFilteredLinear3V(const fvMesh& mesh)
        //:
        //    deviceSurfaceInterpolationScheme<Type>(mesh)
        //{
        //}

        ////- Construct from Istream
        //deviceFilteredLinear3V(const fvMesh& mesh, Istream&, is)
        //:
        //    deviceSurfaceInterpolationScheme<vector>(mesh),
        //    k_(readScalar(is))
        //{
        //    if (k_ < 0 || k_ > 1)
        //    {
        //        FatalIOErrorInFunction(is)
        //            << "coefficient = " << k_
        //            << " should be >= 0 and <= 1"
        //            << exit(FatalIOError);
        //    }
        //}

        //- Construct from faceFlux and Istream
        deviceFilteredLinear3V
        (
            const fvMesh& mesh,
            const deviceSurfaceScalarField& faceFlux,
            Istream& is
        )
        :
            deviceSurfaceInterpolationScheme<Type>(mesh),
            k_(readScalar(is)),
            faceFlux_(faceFlux)
        {
            if (k_ < 0 || k_ > 1)
            {
                FatalIOErrorInFunction(is)
                    << "coefficient = " << k_
                    << " should be >= 0 and <= 1"
                    << exit(FatalIOError);
            }
        }

        //- Construct from faceFlux and Istream
        deviceFilteredLinear3V
        (
            const fvMesh& mesh,
            Istream& is
        )
        :
            deviceSurfaceInterpolationScheme<Type>(mesh),
            k_(readScalar(is)),
            faceFlux_(nullptr)
        {
            if (k_ < 0 || k_ > 1)
            {
                FatalIOErrorInFunction(is)
                    << "coefficient = " << k_
                    << " should be >= 0 and <= 1"
                    << exit(FatalIOError);
            }
        }

    // Member Functions

        //- Return the interpolation weighting factors
        tmp<deviceSurfaceScalarField> weights
        (
            const deviceGeometricField<Type, fvPatchField, volMesh>& vf
        ) const
        {
            return this->weights
            (
                vf,
                vf.mesh().deviceSurfaceInterpolation::weights(),
                this->limiter(vf)
            );
        }

        ////- Return the interpolation weighting factors for the given field,
        ////  by limiting the given weights with the given limiter
        //tmp<deviceSurfaceScalarField> weights
        //(
        //    const deviceGeometricField<Type, fvPatchField, volMesh>&,
        //    const deviceSurfaceScalarField& CDweights,
        //    tmp<deviceSurfaceScalarField> tLimiter
        //) const
        //{
        //    NotImplemented;
        //}
        //- Return the interpolation weighting factors for the given field,
        //  by limiting the given weights with the given limiter
        tmp<deviceSurfaceScalarField> weights
        (
            const deviceGeometricField<Type, fvPatchField, volMesh>&,
            const deviceSurfaceScalarField& CDweights,
            tmp<deviceSurfaceScalarField> tLimiter
        ) const;

        //- Return the interpolation weighting factors
        tmp<deviceSurfaceScalarField> limiter
        (
            const deviceGeometricField<Type, fvPatchField, volMesh>&
        ) const;
};
// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

} // End namespace Foam

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

#endif

// ************************************************************************* //

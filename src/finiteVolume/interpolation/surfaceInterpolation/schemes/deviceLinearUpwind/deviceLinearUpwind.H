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
    Foam::deviceLinearUpwind

Group
    grpFvSurfaceInterpolationSchemes

Description
    linearUpwind interpolation scheme class derived from upwind and returns
    upwind weighting factors and also applies a gradient-based explicit
    correction.

SourceFiles
    deviceLinearUpwind.C

\*---------------------------------------------------------------------------*/

#ifndef deviceLinearUpwind_H
#define deviceLinearUpwind_H

#include "deviceUpwind.H"
#include "deviceGaussGrad.H"
#include "deviceVolFieldsFwd.H"
#include "deviceLinearUpwindExecutor.H"

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

namespace Foam
{

/*---------------------------------------------------------------------------*\
                           Class deviceLinearUpwind Declaration
\*---------------------------------------------------------------------------*/

template<class Type>
class deviceLinearUpwind
:
    public deviceUpwind<Type>
{
    // Private Data

        // Executor associated with deviceLinearUpwind. (CPU, GPU, openMP, etc.)
        static deviceLinearUpwindExecutor exec_;

        word gradSchemeName_;


    // Private Member Functions

        //- No copy construct
        deviceLinearUpwind(const deviceLinearUpwind&) = delete;

        //- No copy assignment
        void operator=(const deviceLinearUpwind&) = delete;


public:

    //- Runtime type information
    TypeName("linearUpwind");


    // Constructors

        //- Construct from faceFlux
        deviceLinearUpwind
        (
            const fvMesh& mesh,
            const deviceSurfaceScalarField& faceFlux
        )
        :
            deviceUpwind<Type>(mesh, faceFlux),
            gradSchemeName_("grad")
        {}

        //- Construct from Istream.
        //  The name of the flux field is read from the Istream and looked-up
        //  from the mesh objectRegistry
        deviceLinearUpwind
        (
            const fvMesh& mesh,
            Istream& schemeData
        )
        :
            deviceUpwind<Type>(mesh, schemeData),
            gradSchemeName_(schemeData)
        {}

        //- Construct from faceFlux and Istream
        deviceLinearUpwind
        (
            const fvMesh& mesh,
            const deviceSurfaceScalarField& faceFlux,
            Istream& schemeData
        )
        :
            deviceUpwind<Type>(mesh, faceFlux, schemeData),
            gradSchemeName_(schemeData)
        {}


    // Member Functions

        //- Return true if this scheme uses an explicit correction
        virtual bool corrected() const
        {
            return true;
        }

        //- Return the explicit correction to the face-interpolate
        virtual tmp<deviceGeometricField<Type, fvsPatchField, surfaceMesh>>
        correction
        (
            const deviceGeometricField<Type, fvPatchField, volMesh>&
        ) const;
};


// Specialize for volVectorField to support cached gradients
template<>
tmp<deviceSurfaceVectorField> deviceLinearUpwind<vector>::correction
(
    const deviceVolVectorField& vf
) const;


// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

} // End namespace Foam

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

#endif

// ************************************************************************* //

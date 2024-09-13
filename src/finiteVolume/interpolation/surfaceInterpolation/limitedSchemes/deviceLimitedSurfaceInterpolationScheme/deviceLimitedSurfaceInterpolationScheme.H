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
    Foam::deviceLimitedSurfaceInterpolationScheme

Group
    grpFvLimitedSurfaceInterpolationSchemes

Description
    Abstract base class for limited surface interpolation schemes.

SourceFiles
    deviceLimitedSurfaceInterpolationScheme.C

\*---------------------------------------------------------------------------*/

#ifndef deviceLimitedSurfaceInterpolationScheme_H
#define deviceLimitedSurfaceInterpolationScheme_H

#include "deviceSurfaceInterpolationScheme.H"
#include "deviceLimitedSurfaceInterpolationSchemeExecutor.H"

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

namespace Foam
{

/*---------------------------------------------------------------------------*\
                 Class deviceLimitedSurfaceInterpolationScheme Declaration
\*---------------------------------------------------------------------------*/

template<class Type>
class deviceLimitedSurfaceInterpolationScheme
:
    public deviceSurfaceInterpolationScheme<Type>
{
        //- Executor associated with deviceLimitedSurfaceInterpolationScheme. (CPU, GPU, openMP, etc.)
        static deviceLimitedSurfaceInterpolationSchemeExecutor exec_;

        // Private Member Functions

        //- No copy construct
        deviceLimitedSurfaceInterpolationScheme
        (
            const deviceLimitedSurfaceInterpolationScheme&
        ) = delete;

        //- No copy assignment
        void operator=(const deviceLimitedSurfaceInterpolationScheme&) = delete;


protected:

    // Protected data

        const deviceSurfaceScalarField& faceFlux_;


public:

    //- Runtime type information
    TypeName("deviceLimitedSurfaceInterpolationScheme");


    // Declare run-time constructor selection tables

        declareRunTimeSelectionTable
        (
            tmp,
            deviceLimitedSurfaceInterpolationScheme,
            Mesh,
            (
                const fvMesh& mesh,
                Istream& schemeData
            ),
            (mesh, schemeData)
        );

        declareRunTimeSelectionTable
        (
            tmp,
            deviceLimitedSurfaceInterpolationScheme,
            MeshFlux,
            (
                const fvMesh& mesh,
                const deviceSurfaceScalarField& faceFlux,
                Istream& schemeData
            ),
            (mesh, faceFlux, schemeData)
        );


    // Constructors

        //- Construct from mesh and faceFlux
        deviceLimitedSurfaceInterpolationScheme
        (
            const fvMesh& mesh,
            const deviceSurfaceScalarField& faceFlux
        )
        :
            deviceSurfaceInterpolationScheme<Type>(mesh),
            faceFlux_(faceFlux)
        {}


        //- Construct from mesh and Istream.
        //  The name of the flux field is read from the Istream and looked-up
        //  from the mesh objectRegistry
        deviceLimitedSurfaceInterpolationScheme
        (
            const fvMesh& mesh,
            Istream& is
        )
        :
            deviceSurfaceInterpolationScheme<Type>(mesh),
            faceFlux_
            (
                mesh.lookupObject<deviceSurfaceScalarField>
                (
                    word(is)
                )
            )
        {}


    // Selectors

        //- Return new tmp interpolation scheme
        static tmp<deviceLimitedSurfaceInterpolationScheme<Type>> New
        (
            const fvMesh& mesh,
            Istream& schemeData
        );

        //- Return new tmp interpolation scheme
        static tmp<deviceLimitedSurfaceInterpolationScheme<Type>> New
        (
            const fvMesh& mesh,
            const deviceSurfaceScalarField& faceFlux,
            Istream& schemeData
        );


    //- Destructor
    virtual ~deviceLimitedSurfaceInterpolationScheme();


    // Member Functions

        //- Return the interpolation weighting factors
        virtual tmp<deviceSurfaceScalarField> limiter
        (
            const deviceGeometricField<Type, fvPatchField, volMesh>&
        ) const = 0;

        //- Return the interpolation weighting factors for the given field,
        //  by limiting the given weights with the given limiter
        tmp<deviceSurfaceScalarField> weights
        (
            const deviceGeometricField<Type, fvPatchField, volMesh>&,
            const deviceSurfaceScalarField& CDweights,
            tmp<deviceSurfaceScalarField> tLimiter
        ) const;

        //- Return the interpolation weighting factors for the given field
        virtual tmp<deviceSurfaceScalarField> weights
        (
            const deviceGeometricField<Type, fvPatchField, volMesh>&
        ) const;

        //- Return the interpolation weighting factors
        virtual tmp<deviceGeometricField<Type, fvsPatchField, surfaceMesh>>
        flux
        (
            const deviceGeometricField<Type, fvPatchField, volMesh>&
        ) const;
};


// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

} // End namespace Foam

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

// Add the patch constructor functions to the hash tables

#define makedeviceLimitedSurfaceInterpolationTypeScheme(SS, Type)                    \
                                                                                     \
defineNamedTemplateTypeNameAndDebug(SS<Type>, 0);                                    \
                                                                                     \
deviceSurfaceInterpolationScheme<Type>::addMeshConstructorToTable<SS<Type>>          \
    add##SS##Type##MeshConstructorToTable_;                                          \
                                                                                     \
deviceSurfaceInterpolationScheme<Type>::addMeshFluxConstructorToTable<SS<Type>>      \
    add##SS##Type##MeshFluxConstructorToTable_;                                      \
                                                                                     \
deviceLimitedSurfaceInterpolationScheme<Type>::addMeshConstructorToTable<SS<Type>>   \
    add##SS##Type##MeshConstructorToLimitedTable_;                                   \
                                                                                     \
deviceLimitedSurfaceInterpolationScheme<Type>::                                      \
    addMeshFluxConstructorToTable<SS<Type>>                                          \
    add##SS##Type##MeshFluxConstructorToLimitedTable_;

#define makedeviceLimitedSurfaceInterpolationScheme(SS)                              \
                                                                                     \
makedeviceLimitedSurfaceInterpolationTypeScheme(SS, scalar)                          \
makedeviceLimitedSurfaceInterpolationTypeScheme(SS, vector)                          \
makedeviceLimitedSurfaceInterpolationTypeScheme(SS, tensor)


// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

#ifdef NoRepository
    #include "deviceLimitedSurfaceInterpolationScheme.C"
#endif

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

#endif

// ************************************************************************* //

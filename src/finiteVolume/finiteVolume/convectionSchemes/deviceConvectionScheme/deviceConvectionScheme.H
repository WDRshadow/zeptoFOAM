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
    Foam::fv::deviceConvectionScheme

Group
    grpFvConvectionSchemes

Description
    Abstract base class for convection schemes.

SourceFiles
    deviceConvectionScheme.C

\*---------------------------------------------------------------------------*/

#ifndef deviceConvectionScheme_H
#define deviceConvectionScheme_H

#include "tmp.H"
#include "typeInfo.H"
#include "runTimeSelectionTables.H"
#include "deviceVolumeField.H"
#include "deviceSurfaceField.H"

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

namespace Foam
{

template<template<class> class deviceField, class Type>
class deviceFvMatrix;


class fvMesh;

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

namespace fv
{

/*---------------------------------------------------------------------------*\
                           Class deviceConvectionScheme Declaration
\*---------------------------------------------------------------------------*/

template<template<class> class deviceField, class Type>
class deviceConvectionScheme
:
    public refCount
{
    // Private data

        const fvMesh& mesh_;


public:

    //- Runtime type information
    virtual const word& type() const = 0;


    // Declare run-time constructor selection tables

        declareRunTimeSelectionTable
        (
            tmp,
            deviceConvectionScheme,
            Istream,
            (
                const fvMesh& mesh,
                const deviceSurfaceField<deviceField, scalar>& faceFlux,
                Istream& schemeData
            ),
            (mesh, faceFlux, schemeData)
        );

    // Constructors

        //- Copy construct
        deviceConvectionScheme(const deviceConvectionScheme&);

        //- Construct from mesh, flux and Istream
        deviceConvectionScheme
        (
            const fvMesh& mesh,
            const deviceSurfaceField<deviceField, scalar>&
        )
        :
            mesh_(mesh)
        {}


    // Selectors

        //- Return a pointer to a new convectionScheme created on freestore
        static tmp<deviceConvectionScheme<deviceField, Type>> New
        (
            const fvMesh& mesh,
            const deviceSurfaceField<deviceField, scalar>& faceFlux,
            Istream& schemeData
        );


    //- Destructor
    virtual ~deviceConvectionScheme();


    // Member Functions

        //- Return mesh reference
        const fvMesh& mesh() const
        {
            return mesh_;
        }

        virtual tmp<deviceSurfaceField<deviceField, Type>>
        interpolate
        (
            const deviceSurfaceField<deviceField, scalar>&,
            const deviceVolumeField<deviceField, Type>&
        ) const = 0;

        virtual tmp<deviceSurfaceField<deviceField, Type>> flux
        (
            const deviceSurfaceField<deviceField, scalar>&,
            const deviceVolumeField<deviceField, Type>&
        ) const = 0;

        virtual tmp<deviceFvMatrix<deviceField, Type>> fvmDiv
        (
            const deviceSurfaceField<deviceField, scalar>&,
            const deviceVolumeField<deviceField, Type>&
        ) const = 0;

        // virtual tmp<GeometricField<Type, fvPatchField, volMesh>> fvcDiv
        // (
        //    const surfaceScalarField&,
        //    const GeometricField<Type, fvPatchField, volMesh>&
        // ) const = 0;


    // Member operators

        void operator=(const deviceConvectionScheme<deviceField, Type>&);
};


// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

} // End namespace fv

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

} // End namespace Foam

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

// Add the patch constructor functions to the hash tables

#define makedeviceFvConvectionTypeScheme(SS, deviceField, Type)                                                \
    typedef Foam::fv::SS<Foam::deviceField, Foam::Type> SS##deviceField##Type;                                 \
    defineNamedTemplateTypeNameAndDebug(SS##deviceField##Type, 0);                                             \
                                                                                                               \
    namespace Foam                                                                                             \
    {                                                                                                          \
        namespace fv                                                                                           \
        {                                                                                                      \
            typedef SS<deviceField, Type> SS##deviceField##Type;                                               \
                                                                                                               \
            deviceConvectionScheme<deviceField, Type>::addIstreamConstructorToTable<SS<deviceField, Type>>     \
                add##SS##deviceField##Type##IstreamConstructorToTable_;                                        \
        }                                                                                                      \
    }

#ifdef have_cuda
#define makedeviceFvConvectionScheme(SS)                                       \
                                                                               \
makedeviceFvConvectionTypeScheme(SS, cudaField, scalar)                        \
makedeviceFvConvectionTypeScheme(SS, cudaField, vector)                        \
makedeviceFvConvectionTypeScheme(SS, cudaField, tensor)
#else
#define makedeviceFvConvectionScheme(SS)                                       \
                                                                               \
makedeviceFvConvectionTypeScheme(SS, cpuField, scalar)                         \
makedeviceFvConvectionTypeScheme(SS, cpuField, vector)                         \
makedeviceFvConvectionTypeScheme(SS, cpuField, tensor)
#endif

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

#ifdef NoRepository
    #include "deviceConvectionScheme.C"
#endif

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

#endif

// ************************************************************************* //

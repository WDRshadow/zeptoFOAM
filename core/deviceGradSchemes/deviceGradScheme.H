/*---------------------------------------------------------------------------*\
  =========                 |
  \\      /  F ield         | OpenFOAM: The Open Source CFD Toolbox
   \\    /   O peration     |
    \\  /    A nd           | www.openfoam.com
     \\/     M anipulation  |
-------------------------------------------------------------------------------
    Copyright (C) 2011-2016 OpenFOAM Foundation
    Copyright (C) 2019-2021 OpenCFD Ltd.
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
    Foam::fv::deviceGradScheme

Description
    Abstract base class for gradient schemes.

SourceFiles
    deviceGradScheme.C

\*---------------------------------------------------------------------------*/

#ifndef deviceGradScheme_H
#define deviceGradScheme_H

#include "tmp.H"
#include "deviceVolumeField.H"
#include "typeInfo.H"
#include "runTimeSelectionTables.H"

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

namespace Foam
{

class fvMesh;

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

namespace fv
{

/*---------------------------------------------------------------------------*\
                           Class deviceGradScheme Declaration
\*---------------------------------------------------------------------------*/

template<template<class> class deviceField, class Type>
class deviceGradScheme
:
    public refCount
{
    // Private Data

        //- Reference to mesh
        const fvMesh& mesh_;


    // Private Member Functions

        //- No copy construct
        deviceGradScheme(const deviceGradScheme&) = delete;

        //- No copy assignment
        void operator=(const deviceGradScheme&) = delete;


public:

    //- Runtime type information
    virtual const word& type() const = 0;


    // Declare run-time constructor selection tables

        declareRunTimeSelectionTable
        (
            tmp,
            deviceGradScheme,
            Istream,
            (const fvMesh& mesh, Istream& schemeData),
            (mesh, schemeData)
        );


    // Constructors

        //- Construct from mesh
        deviceGradScheme(const fvMesh& mesh)
        :
            mesh_(mesh)
        {}


    // Selectors

        //- Return a pointer to a new gradScheme created on freestore
        static tmp<deviceGradScheme<deviceField, Type>> New
        (
            const fvMesh& mesh,
            Istream& schemeData
        );


    //- Destructor
    virtual ~deviceGradScheme() = default;


    // Member Functions

        //- Return const reference to mesh
        const fvMesh& mesh() const
        {
            return mesh_;
        }

        //- Calculate and return the grad of the given field.
        //  Used by grad either to recalculate the cached gradient when it is
        //  out of date with respect to the field or when it is not cached.
        virtual tmp
        <
            deviceVolumeField
            <deviceField, typename outerProduct<vector, Type>::type>
        > calcGrad
        (
            const deviceVolumeField<deviceField, Type>&,
            const word& name
        ) const = 0;

        //- Calculate and return the grad of the given field
        //- which may have been cached
        tmp
        <
            deviceVolumeField
            <deviceField, typename outerProduct<vector, Type>::type>
        > grad
        (
            const deviceVolumeField<deviceField, Type>&,
            const word& name
        ) const;

        //- Calculate and return the grad of the given field
        //- with the default name
        //- which may have been cached
        tmp
        <
            deviceVolumeField
            <deviceField, typename outerProduct<vector, Type>::type>
        > grad
        (
            const deviceVolumeField<deviceField, Type>&
        ) const;

        //- Calculate and return the grad of the given field
        //- with the default name
        //- which may have been cached
        tmp
        <
            deviceVolumeField
            <deviceField, typename outerProduct<vector, Type>::type>
        > grad
        (
            const tmp<deviceVolumeField<deviceField, Type>>&
        ) const;
};


// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

} // End namespace fv

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

} // End namespace Foam

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

// Add the patch constructor functions to the hash tables

#define makedeviceFvGradTypeScheme(SS, deviceField, Type)                                                      \
    typedef Foam::fv::SS<Foam::deviceField, Foam::Type> SS##deviceField##Type;                                 \
    defineNamedTemplateTypeNameAndDebug(SS##deviceField##Type, 0);                                             \
                                                                                                               \
    namespace Foam                                                                                             \
    {                                                                                                          \
        namespace fv                                                                                           \
        {                                                                                                      \
            deviceGradScheme<deviceField, Type>::addIstreamConstructorToTable<SS<deviceField, Type>>           \
                add##SS##deviceField##Type##IstreamConstructorToTable_;                                        \
        }                                                                                                      \
    }


#ifdef have_cuda
#define makedeviceFvGradScheme(SS)                                                                             \
                                                                                                               \
makedeviceFvGradTypeScheme(SS, cudaField, scalar)                                                              \
// makedeviceFvGradTypeScheme(SS, cudaField, vector)
#else
#define makedeviceFvGradScheme(SS)                                                                             \
                                                                                                               \
makedeviceFvGradTypeScheme(SS, cpuField, scalar)                                                               \
// makedeviceFvGradTypeScheme(SS, cpuField, vector)
#endif


// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

#ifdef NoRepository
    #include "deviceGradScheme.C"
 #endif

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

#endif

// ************************************************************************* //

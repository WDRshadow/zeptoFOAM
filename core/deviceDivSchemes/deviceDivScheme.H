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
    Foam::fv::deviceDivScheme

Group
    grpFvDivSchemes

Description
    Abstract base class for div schemes.

SourceFiles
    deviceDivScheme.C

\*---------------------------------------------------------------------------*/

#ifndef deviceDivScheme_H
#define deviceDivScheme_H

#include "tmp.H"
#include "deviceSurfaceInterpolationScheme.H"
#include "deviceVolumeField.H"
#include "deviceLinear.H"
#include "typeInfo.H"
#include "runTimeSelectionTables.H"
#include "kernels.H"
#ifdef have_cuda
#include "cudaField.H"
#else
#include "cpuField.H"
#endif


// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

namespace Foam
{

// template<class Type>
// class fvMatrix;

class fvMesh;

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

namespace fv
{

/*---------------------------------------------------------------------------*\
                           Class deviceDivScheme Declaration
\*---------------------------------------------------------------------------*/

template<template<class> class deviceField, class Type>
class deviceDivScheme
:
    public refCount
{

protected:

    // Protected data

        const fvMesh& mesh_;
        tmp<deviceSurfaceInterpolationScheme<deviceField, Type>> tinterpScheme_;


    // Private Member Functions

        //- No copy construct
        deviceDivScheme(const deviceDivScheme&) = delete;

        //- No copy assignment
        void operator=(const deviceDivScheme&) = delete;


public:

    //- Runtime type information
    virtual const word& type() const = 0;


    // Declare run-time constructor selection tables

        declareRunTimeSelectionTable
        (
            tmp,
            deviceDivScheme,
            Istream,
            (const fvMesh& mesh, Istream& schemeData),
            (mesh, schemeData)
        );


    // Constructors

        //- Construct from mesh
        deviceDivScheme(const fvMesh& mesh)
        :
            mesh_(mesh),
            tinterpScheme_(new deviceLinear<deviceField, Type>(mesh))
        {}

        //- Construct from mesh and Istream
        deviceDivScheme(const fvMesh& mesh, Istream& is)
        :
            mesh_(mesh),
            tinterpScheme_(deviceSurfaceInterpolationScheme<deviceField, Type>::New(mesh, is))
        {}


    // Selectors

        //- Return a pointer to a new divScheme created on freestore
        static tmp<deviceDivScheme<deviceField, Type>> New
        (
            const fvMesh& mesh,
            Istream& schemeData
        );


    //- Destructor
    virtual ~deviceDivScheme() = default;


    // Member Functions

        //- Return mesh reference
        const fvMesh& mesh() const
        {
            return mesh_;
        }

        virtual tmp
        <
            deviceVolumeField
            <deviceField, typename innerProduct<vector, Type>::type>
        > fvcDiv
        (
            const deviceVolumeField<deviceField, Type>&
        ) = 0;
};


// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

} // End namespace fv

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

} // End namespace Foam

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

// Add the patch constructor functions to the hash tables

#define makedeviceFvDivTypeScheme(SS, deviceField, Type)                                                       \
    typedef Foam::fv::SS<Foam::deviceField, Foam::Type> SS##deviceField##Type;                                 \
    defineNamedTemplateTypeNameAndDebug(SS##deviceField##Type, 0);                                             \
                                                                                                               \
    namespace Foam                                                                                             \
    {                                                                                                          \
        namespace fv                                                                                           \
        {                                                                                                      \
            deviceDivScheme<deviceField, Type>::addIstreamConstructorToTable<SS<deviceField, Type>>            \
                add##SS##deviceField##Type##IstreamConstructorToTable_;                                        \
        }                                                                                                      \
    }

#ifdef have_cuda
#define makedeviceFvDivScheme(SS)                                                 \
    makedeviceFvDivTypeScheme(SS, cudaField, vector)                              
#else
#define makedeviceFvDivScheme(SS)                                                 \
    makedeviceFvDivTypeScheme(SS, cpuField, vector)                               
#endif


// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

#ifdef NoRepository
    #include "deviceDivScheme.C"
#endif

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

#endif

// ************************************************************************* //

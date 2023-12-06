/*---------------------------------------------------------------------------*\
  =========                 |
  \\      /  F ield         | OpenFOAM: The Open Source CFD Toolbox
   \\    /   O peration     |
    \\  /    A nd           | www.openfoam.com
     \\/     M anipulation  |
-------------------------------------------------------------------------------
    Copyright (C) 2011-2016 OpenFOAM Foundation
    Copyright (C) 2021 OpenCFD Ltd.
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
    Foam::fv::deviceSnGradScheme

Group
    grpFvSnGradSchemes

Description
    Abstract base class for runtime selected \c snGrad surface
    normal gradient schemes.

    A surface normal gradient is evaluated at a cell face. It
    is the normal-to-face component of the gradient of
    values at the centres of two cells that the face connects.

    Unit-surface-normal vector decomposition is based on the
    so-called over-relaxed approach. Orthogonal components are
    treated implicitly and non-orthogonal components are treated
    explicitly with (or without) various limiters.

SourceFiles
    deviceSnGradScheme.C

\*---------------------------------------------------------------------------*/

#ifndef deviceSnGradScheme_H
#define deviceSnGradScheme_H

#include "tmp.H"
#include "deviceVolumeField.H"
#include "deviceSurfaceField.H"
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
                        Class deviceSnGradScheme Declaration
\*---------------------------------------------------------------------------*/

template<template<class> class deviceField, class Type>
class deviceSnGradScheme
:
    public refCount
{
    // Private Data

        //- Hold const reference to mesh
        const fvMesh& mesh_;


    // Private Member Functions

        //- No copy construct
        deviceSnGradScheme(const deviceSnGradScheme&) = delete;

        //- No copy assignment
        void operator=(const deviceSnGradScheme&) = delete;


public:

    //- Runtime type information
    virtual const word& type() const = 0;


    // Declare run-time constructor selection tables

        declareRunTimeSelectionTable
        (
            tmp,
            deviceSnGradScheme,
            Mesh,
            (const fvMesh& mesh, Istream& schemeData),
            (mesh, schemeData)
        );


    // Constructors

        //- Construct from mesh
        deviceSnGradScheme(const fvMesh& mesh)
        :
            mesh_(mesh)
        {}


    // Selectors

        //- Return new tmp interpolation scheme
        static tmp<deviceSnGradScheme<deviceField, Type>> New
        (
            const fvMesh& mesh,
            Istream& schemeData
        );


    //- Destructor
    virtual ~deviceSnGradScheme() = default;


    // Member Functions

        //- Return const reference to mesh
        const fvMesh& mesh() const
        {
            return mesh_;
        }

        //- Return the snGrad of the given cell field
        //- by using the given deltaCoeffs
        static tmp<deviceSurfaceField<deviceField, Type>>
        snGrad
        (
            const deviceVolumeField<deviceField, Type>&,
            const deviceSurfaceField<deviceField, scalar>&,
            const word& snGradName = "snGrad"
        );

        //- Return the sndGrad of the given cell field
        static tmp<deviceSurfaceField<deviceField, Type>>
        sndGrad
        (
            const deviceVolumeField<deviceField, Type>&,
            const word& snGradName = "sndGrad"
        );

        //- Return the interpolation weighting factors for the given field
        virtual const deviceSurfaceField<deviceField, scalar>& deltaCoeffs
        (
            const deviceVolumeField<deviceField, Type>&
        ) const = 0;

        //- Return true if this scheme uses an explicit correction
        virtual bool corrected() const noexcept
        {
            return false;
        }

        //- Return the explicit correction to the snGrad for the given field
        virtual tmp<deviceSurfaceField<deviceField, Type>>
        correction(const deviceVolumeField<deviceField, Type>&) const
        {
            return nullptr;
        }

        //- Return the snGrad of the given cell field
        //- with explicit correction
        virtual tmp<deviceSurfaceField<deviceField, Type>>
        snGrad(const deviceVolumeField<deviceField, Type>&) const;

        //- Return the snGrad of the given tmp cell field
        //- with explicit correction
        tmp<deviceSurfaceField<deviceField, Type>>
        snGrad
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

#define makedeviceSnGradTypeScheme(SS, deviceField, Type)                                                   \
    typedef Foam::fv::SS<Foam::deviceField, Foam::Type> SS##deviceField##Type;                              \
    defineNamedTemplateTypeNameAndDebug(SS##deviceField##Type, 0);                                          \
                                                                                                            \
    namespace Foam                                                                                          \
    {                                                                                                       \
        namespace fv                                                                                        \
        {                                                                                                   \
            deviceSnGradScheme<deviceField, Type>::addMeshConstructorToTable<SS<deviceField,Type>>          \
                add##SS##deviceField##Type##MeshConstructorToTable_;                                        \
        }                                                                                                   \
    }

#ifdef have_cuda
#define makedeviceSnGradScheme(SS)                                                                          \
                                                                                                            \
makedeviceSnGradTypeScheme(SS, cudaField, scalar)                                                           \
makedeviceSnGradTypeScheme(SS, cudaField, vector)
#else
#define makedeviceSnGradScheme(SS)                                                                          \
                                                                                                            \
makedeviceSnGradTypeScheme(SS, cpuField, scalar)                                                            \
makedeviceSnGradTypeScheme(SS, cpuField, vector)
#endif


// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

// #ifdef NoRepository
//    #include "deviceSnGradScheme.C"
// #endif

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

#endif

// ************************************************************************* //

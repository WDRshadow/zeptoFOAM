/*---------------------------------------------------------------------------*\
  =========                 |
  \\      /  F ield         | OpenFOAM: The Open Source CFD Toolbox
   \\    /   O peration     |
    \\  /    A nd           | www.openfoam.com
     \\/     M anipulation  |
-------------------------------------------------------------------------------
    Copyright (C) 2011-2018 OpenFOAM Foundation
    Copyright (C) 2017 OpenCFD Ltd.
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
    Foam::fv::deviceDdtScheme

Group
    grpFvDdtSchemes

Description
    Abstract base class for ddt schemes on device.

SourceFiles
    deviceDdtScheme.C

\*---------------------------------------------------------------------------*/

#ifndef deviceDdtScheme_H
#define deviceDdtScheme_H

#include "tmp.H"
#include "dimensionedType.H"
#include "volFieldsFwd.H"
#include "surfaceFieldsFwd.H"
#include "typeInfo.H"
#include "runTimeSelectionTables.H"

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

namespace Foam
{

template<template<class> class deviceField, class Type>
class deviceFvMatrix;

template<template<class> class deviceField, class Type>
class deviceVolumeField;

template<template<class> class deviceField, class Type>
class deviceSurfaceField;

class fvMesh;

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

namespace fv
{

/*---------------------------------------------------------------------------*\
                           Class deviceDdtScheme Declaration
\*---------------------------------------------------------------------------*/

template<template<class> class deviceField,  class Type>
class deviceDdtScheme
:
    public refCount
{

protected:

    // Protected data

        const fvMesh& mesh_;

        //- Input for fvcDdtPhiCoeff
        //  If set to -1 (default) the code will calculate the coefficient
        //  If > 0 the coupling coeff is set to this value
        scalar ddtPhiCoeff_;


    // Private Member Functions

        //- No copy construct
        deviceDdtScheme(const deviceDdtScheme&) = delete;

        //- No copy assignment
        void operator=(const deviceDdtScheme&) = delete;


public:

    //- Runtime type information
    virtual const word& type() const = 0;


    // Declare run-time constructor selection tables

        declareRunTimeSelectionTable
        (
            tmp,
            deviceDdtScheme,
            Istream,
            (const fvMesh& mesh, Istream& schemeData),
            (mesh, schemeData)
        );


    // Constructors

        //- Construct from mesh
        deviceDdtScheme(const fvMesh& mesh)
        :
            mesh_(mesh),
            ddtPhiCoeff_(-1)
        {}

        //- Construct from mesh and Istream
        deviceDdtScheme(const fvMesh& mesh, Istream& is)
        :
            mesh_(mesh),
            ddtPhiCoeff_(-1)
        {}


    // Selectors

        //- Return a pointer to a new ddtScheme created on freestore
        static tmp<deviceDdtScheme<deviceField, Type>> New
        (
            const fvMesh& mesh,
            Istream& schemeData
        );


    //- Destructor
    virtual ~deviceDdtScheme() = default;


    // Member Functions

        //- Return mesh reference
        const fvMesh& mesh() const
        {
            return mesh_;
        }

        virtual tmp<deviceFvMatrix<deviceField, Type>> fvmDdt
        (
            const deviceVolumeField<deviceField, Type>&
        ) = 0;

        typedef deviceSurfaceField
        <
            deviceField,
            typename flux<Type>::type
        >fluxFieldType;

        tmp<deviceSurfaceField<deviceField, scalar>> fvcDdtPhiCoeff
        (
            const deviceVolumeField<deviceField, Type>& U,
            const fluxFieldType& phi,
            const fluxFieldType& phiCorr
        );

        virtual tmp<fluxFieldType> fvcDdtPhiCorr
        (
            const deviceVolumeField<deviceField, Type>& U,
            const fluxFieldType& phi
        ) = 0;

};


// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

} // End namespace fv

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

} // End namespace Foam

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

// Add the patch constructor functions to the hash tables

#define makedeviceFvDdtTypeScheme(SS, deviceField, Type)                                                 \
    typedef Foam::fv::SS<Foam::deviceField, Foam::Type> SS##deviceField##Type;                           \
    defineNamedTemplateTypeNameAndDebug(SS##deviceField##Type, 0);                                       \
                                                                                                         \
    namespace Foam                                                                                       \
    {                                                                                                    \
        namespace fv                                                                                     \
        {                                                                                                \
            deviceDdtScheme<deviceField, Type>::addIstreamConstructorToTable<SS<deviceField, Type>>      \
                add##SS##deviceField##Type##IstreamConstructorToTable_;                                  \
        }                                                                                                \
    }

#define makedeviceFvDdtScheme(SS, deviceField)                                                           \
                                                                                                         \
makedeviceFvDdtTypeScheme(SS, deviceField, scalar)                                                       \
makedeviceFvDdtTypeScheme(SS, deviceField, vector)                                                       /* \
makedeviceFvDdtTypeScheme(SS, deviceField, sphericalTensor)                                              \
makedeviceFvDdtTypeScheme(SS, deviceField, symmTensor)                                                   \
makedeviceFvDdtTypeScheme(SS, deviceField, tensor)                                                       \
                                                                                                         \
*/

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

#ifdef NoRepository
   #include "deviceDdtScheme.C"
#endif

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

#endif

// ************************************************************************* //

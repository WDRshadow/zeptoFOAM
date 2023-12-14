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
    Foam::fv::deviceLaplacianScheme

Group
    grpFvLaplacianSchemes

Description
    Abstract base class for laplacian schemes on GPU.

SourceFiles
    deviceLaplacianScheme.C

\*---------------------------------------------------------------------------*/

#ifndef deviceLaplacianScheme_H
#define deviceLaplacianScheme_H

#include "tmp.H"
#include "deviceLinear.H"
#include "deviceSurfaceInterpolationScheme.H"
#include "deviceSnGradScheme.H"
#include "deviceOrthogonalSnGrad.H"
#include "typeInfo.H"
#include "runTimeSelectionTables.H"
#ifdef have_cuda
#include "cudaField.H"
#else
#include "cpuField.H"
#endif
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
                           Class deviceLaplacianScheme Declaration
\*---------------------------------------------------------------------------*/

template<template<class> class deviceField, class Type, class GType>
class deviceLaplacianScheme
:
    public refCount
{

protected:

    // Protected data

        const fvMesh& mesh_;
        tmp<deviceSurfaceInterpolationScheme<deviceField, GType>> tinterpGammaScheme_;
        tmp<deviceSnGradScheme<deviceField, Type>> tsnGradScheme_;


private:

    // Private Member Functions

        //- No copy construct
        deviceLaplacianScheme(const deviceLaplacianScheme&) = delete;

        //- No copy assignment
        void operator=(const deviceLaplacianScheme&) = delete;


public:

    //- Runtime type information
    virtual const word& type() const = 0;

    // Declare run-time constructor selection tables

        declareRunTimeSelectionTable
        (
            tmp,
            deviceLaplacianScheme,
            Istream,
            (const fvMesh& mesh, Istream& schemeData),
            (mesh, schemeData)
        );


    // Constructors

        //- Construct from mesh
        deviceLaplacianScheme(const fvMesh& mesh)
        :
            mesh_(mesh),
            tinterpGammaScheme_(new deviceLinear<deviceField, GType>(mesh)),
            tsnGradScheme_(new deviceOrthogonalSnGrad<deviceField, Type>(mesh))  // default should be deviceCorrectedSnGrad
        {}

        //- Construct from mesh and Istream
        deviceLaplacianScheme(const fvMesh& mesh, Istream& is)
        :
            mesh_(mesh),
            tinterpGammaScheme_(nullptr),
            tsnGradScheme_(nullptr)
        {
            tinterpGammaScheme_ = tmp<deviceSurfaceInterpolationScheme<deviceField, GType>>
            (
                deviceSurfaceInterpolationScheme<deviceField, GType>::New(mesh, is)
            );

            tsnGradScheme_ = tmp<deviceSnGradScheme<deviceField, Type>>
            (
                deviceSnGradScheme<deviceField, Type>::New(mesh, is)
            );
        }

        //- Return a pointer to a new laplacianScheme created on freestore
        static tmp<deviceLaplacianScheme<deviceField, Type, GType>> New
        (
            const fvMesh& mesh,
            Istream& schemeData
        );


    //- Destructor
    virtual ~deviceLaplacianScheme() = default;


    // Member Functions

        //- Return mesh reference
        const fvMesh& mesh() const
        {
            return mesh_;
        }

        virtual tmp<deviceFvMatrix<deviceField, Type>> fvmLaplacian
        (
            const deviceSurfaceField<deviceField, GType>&,
            const deviceVolumeField<deviceField, Type>&
        ) = 0;

        virtual tmp<deviceFvMatrix<deviceField, Type>> fvmLaplacian
        (
            const deviceVolumeField<deviceField, GType>&,
            const deviceVolumeField<deviceField, Type>&
        );
};


// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

} // End namespace fv

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

} // End namespace Foam

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

// Add the patch constructor functions to the hash tables

#define makedeviceFvLaplacianTypeScheme(SS, deviceField, Type, GType)                                          \
    typedef Foam::fv::SS<Foam::deviceField, Foam::Type, Foam::GType> SS##deviceField##Type##GType;             \
    defineNamedTemplateTypeNameAndDebug(SS##deviceField##Type##GType, 0);                                      \
                                                                                                               \
    namespace Foam                                                                                             \
    {                                                                                                          \
        namespace fv                                                                                           \
        {                                                                                                      \
            typedef SS<deviceField, Type, GType> SS##deviceField##Type##GType;                                 \
                                                                                                               \
            deviceLaplacianScheme<deviceField, Type, GType>::                                                  \
                addIstreamConstructorToTable<SS<deviceField, Type, GType>>                                     \
                add##SS##deviceField##Type##GType##IstreamConstructorToTable_;                                 \
        }                                                                                                      \
    }


#define makedeviceFvLaplacianScheme_dev(SS, deviceField)                \
                                                                        \
makedeviceFvLaplacianTypeScheme(SS, deviceField, scalar, scalar)        \
makedeviceFvLaplacianTypeScheme(SS, deviceField, vector, scalar)        /* \
makeFvLaplacianTypeScheme(SS, deviceField, symmTensor, scalar)          \
makeFvLaplacianTypeScheme(SS, deviceField, tensor, scalar)              \
makeFvLaplacianTypeScheme(SS, deviceField, scalar, vector)              \
makeFvLaplacianTypeScheme(SS, deviceField, symmTensor, vector)          \
makeFvLaplacianTypeScheme(SS, deviceField, tensor, vector)              \
makeFvLaplacianTypeScheme(SS, deviceField, scalar, sphericalTensor)     \
makeFvLaplacianTypeScheme(SS, deviceField, symmTensor, sphericalTensor) \
makeFvLaplacianTypeScheme(SS, deviceField, tensor, sphericalTensor)     \
makeFvLaplacianTypeScheme(SS, deviceField, scalar, symmTensor)          \
makeFvLaplacianTypeScheme(SS, deviceField, symmTensor, symmTensor)      \
makeFvLaplacianTypeScheme(SS, deviceField, tensor, symmTensor)          \
makeFvLaplacianTypeScheme(SS, deviceField, scalar, tensor)              \
makeFvLaplacianTypeScheme(SS, deviceField, symmTensor, tensor)          \
makeFvLaplacianTypeScheme(SS, deviceField, tensor, tensor) */

#ifdef have_cuda
#define makedeviceFvLaplacianScheme(SS)                \
        makedeviceFvLaplacianScheme_dev(SS, cudaField)
#else
#define makedeviceFvLaplacianScheme(SS)                \
        makedeviceFvLaplacianScheme_dev(SS, cpuField)
#endif

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

#ifdef NoRepository
    #include "deviceLaplacianScheme.C"
#endif

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

#endif

// ************************************************************************* //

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
#include "deviceField.H"
#include "deviceVolumeField.H"
#include "deviceSurfaceField.H"

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

namespace Foam
{

// Forward declarations
template<class Type> class deviceFvMatrix;
class fvMesh;

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

namespace fv
{

/*---------------------------------------------------------------------------*\
                           Class deviceLaplacianScheme Declaration
\*---------------------------------------------------------------------------*/

template<class Type, class GType>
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
        static tmp<deviceLaplacianScheme<Type, GType>> New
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

        virtual tmp<deviceFvMatrix<Type>> fvmLaplacian
        (
            const deviceSurfaceField<GType>&,
            const deviceVolumeField<Type>&
        ) = 0;

        virtual tmp<deviceFvMatrix<Type>> fvmLaplacian
        (
            const deviceVolumeField<GType>&,
            const deviceVolumeField<Type>&
        );
};


// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

} // End namespace fv

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

} // End namespace Foam

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

// Add the patch constructor functions to the hash tables

#define makedeviceFvLaplacianTypeScheme(SS, Type, GType)           \
    typedef Foam::fv::SS<Foam::Type, Foam::GType> SS##Type##GType; \
    defineNamedTemplateTypeNameAndDebug(SS##Type##GType, 0);       \
                                                                   \
    namespace Foam                                                 \
    {                                                              \
        namespace fv                                               \
        {                                                          \
            typedef SS<Type, GType> SS##Type##GType;               \
                                                                   \
            deviceLaplacianScheme<Type, GType>::                   \
                addIstreamConstructorToTable<SS<Type, GType>>      \
                add##SS##Type##GType##IstreamConstructorToTable_;  \
        }                                                          \
    }


#define makedeviceFvLaplacianScheme(SS)                    \
                                                           \
makedeviceFvLaplacianTypeScheme(SS, scalar, scalar)        \
makedeviceFvLaplacianTypeScheme(SS, vector, scalar)        /* \
makeFvLaplacianTypeScheme(SS, symmTensor, scalar)          \
makeFvLaplacianTypeScheme(SS, tensor, scalar)              \
makeFvLaplacianTypeScheme(SS, scalar, vector)              \
makeFvLaplacianTypeScheme(SS, symmTensor, vector)          \
makeFvLaplacianTypeScheme(SS, tensor, vector)              \
makeFvLaplacianTypeScheme(SS, scalar, sphericalTensor)     \
makeFvLaplacianTypeScheme(SS, symmTensor, sphericalTensor) \
makeFvLaplacianTypeScheme(SS, tensor, sphericalTensor)     \
makeFvLaplacianTypeScheme(SS, scalar, symmTensor)          \
makeFvLaplacianTypeScheme(SS, symmTensor, symmTensor)      \
makeFvLaplacianTypeScheme(SS, tensor, symmTensor)          \
makeFvLaplacianTypeScheme(SS, scalar, tensor)              \
makeFvLaplacianTypeScheme(SS, symmTensor, tensor)          \
makeFvLaplacianTypeScheme(SS, tensor, tensor) */

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

#ifdef NoRepository
    #include "deviceLaplacianScheme.C"
#endif

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

#endif

// ************************************************************************* //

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
#include "typeInfo.H"
#include "runTimeSelectionTables.H"
#include "fvPatchField.H"
#include "fvsPatchField.H"
#include "volMesh.H"
#include "surfaceMesh.H"
#include "deviceVolFieldsFwd.H"
#include "deviceSurfaceFieldsFwd.H"
#include "deviceFvMatricesFwd.H"
#include "deviceDdtSchemeExecutor.H"

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

namespace Foam
{

// Forward declarations
class fvMesh;

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

namespace fv
{

/*---------------------------------------------------------------------------*\
                           Class deviceDdtScheme Declaration
\*---------------------------------------------------------------------------*/

template<class Type>
class deviceDdtScheme
:
    public refCount
{

protected:

    // Protected data

        //- Executor associated with deviceDdtScheme. (CPU, GPU, openMP, etc.)
        static deviceDdtSchemeExecutor exec_;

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
        static tmp<deviceDdtScheme<Type>> New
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

        virtual tmp<deviceFvMatrix<Type>> fvmDdt
        (
            const deviceGeometricField<Type, fvPatchField, volMesh>&
        ) = 0;

        typedef deviceGeometricField
        <
            typename flux<Type>::type,
            fvsPatchField,
            surfaceMesh
        > fluxFieldType;

        tmp<deviceSurfaceScalarField> fvcDdtPhiCoeff
        (
            const deviceGeometricField<Type, fvPatchField, volMesh>& U,
            const fluxFieldType& phi,
            const fluxFieldType& phiCorr
        );

        tmp<deviceSurfaceScalarField> fvcDdtPhiCoeff
        (
            const deviceGeometricField<Type, fvPatchField, volMesh>& U,
            const fluxFieldType& phi
        );

        virtual tmp<fluxFieldType> fvcDdtPhiCorr
        (
            const deviceGeometricField<Type, fvPatchField, volMesh>& U,
            const fluxFieldType& phi
        ) = 0;

};


// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

} // End namespace fv

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

} // End namespace Foam

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

// Add the patch constructor functions to the hash tables

#define makedeviceFvDdtTypeScheme(SS, Type)                               \
    typedef Foam::fv::SS<Foam::Type> SS##Type;                            \
    defineNamedTemplateTypeNameAndDebug(SS##Type, 0);                     \
                                                                          \
    namespace Foam                                                        \
    {                                                                     \
        namespace fv                                                      \
        {                                                                 \
            deviceDdtScheme<Type>::addIstreamConstructorToTable<SS<Type>> \
                add##SS##Type##IstreamConstructorToTable_;                \
        }                                                                 \
    }

#define makedeviceFvDdtScheme(SS)              \
                                               \
makedeviceFvDdtTypeScheme(SS, scalar)          \
makedeviceFvDdtTypeScheme(SS, vector)          /* \
makedeviceFvDdtTypeScheme(SS, sphericalTensor) \
makedeviceFvDdtTypeScheme(SS, symmTensor)      \
makedeviceFvDdtTypeScheme(SS, tensor)
*/

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

#ifdef NoRepository
   #include "deviceDdtScheme.C"
#endif

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

#endif

// ************************************************************************* //

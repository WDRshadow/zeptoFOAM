/*---------------------------------------------------------------------------*\
-------------------------------------------------------------------------------
    Copyright (C) 2023-2024 CINECA
    Copyright (C) 2012-2016 OpenFOAM Foundation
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
    Foam::fv::deviceBoundedDdtScheme

Group
    grpFvDdtSchemes

Description
    Bounded form of the selected ddt scheme.

    Boundedness is achieved by subtracting ddt(phi)*vf or Sp(ddt(rho), vf)
    which is non-conservative if ddt(rho) != 0 but conservative otherwise.

    Can be used for the ddt of bounded scalar properties to improve stability
    if insufficient convergence of the pressure equation causes temporary
    divergence of the flux field.

SourceFiles
    deviceBoundedDdtScheme.C

\*---------------------------------------------------------------------------*/

#ifndef deviceBoundedDdtScheme_H
#define deviceBoundedDdtScheme_H

#include "deviceDdtScheme.H"

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

namespace Foam
{

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

namespace fv
{

/*---------------------------------------------------------------------------*\
                       Class deviceBoundedDdtScheme Declaration
\*---------------------------------------------------------------------------*/

template<class Type>
class deviceBoundedDdtScheme
:
    public fv::deviceDdtScheme<Type>
{
    // Private data

        tmp<fv::deviceDdtScheme<Type>> scheme_;


    // Private Member Functions

        //- No copy construct
        deviceBoundedDdtScheme(const deviceBoundedDdtScheme&) = delete;

        //- No copy assignment
        void operator=(const deviceBoundedDdtScheme&) = delete;


public:

    //- Runtime type information
    TypeName("bounded");


    // Constructors

        //- Construct from mesh and Istream
        deviceBoundedDdtScheme(const fvMesh& mesh, Istream& is)
        :
            deviceDdtScheme<Type>(mesh, is),
            scheme_
            (
                fv::deviceDdtScheme<Type>::New(mesh, is)
            )
        {}


    // Member Functions

        //- Return mesh reference
        const fvMesh& mesh() const
        {
            return fv::deviceDdtScheme<Type>::mesh();
        }

        /* tmp<deviceGeometricField<Type, fvPatchField, volMesh>> fvcDdt
        (
            const dimensioned<Type>&
        );

        tmp<GeometricField<Type, fvPatchField, volMesh>> fvcDdt
        (
            const GeometricField<Type, fvPatchField, volMesh>&
        );

        tmp<GeometricField<Type, fvPatchField, volMesh>> fvcDdt
        (
            const dimensionedScalar&,
            const GeometricField<Type, fvPatchField, volMesh>&
        );

        tmp<GeometricField<Type, fvPatchField, volMesh>> fvcDdt
        (
            const volScalarField&,
            const GeometricField<Type, fvPatchField, volMesh>&
        );

        tmp<GeometricField<Type, fvPatchField, volMesh>> fvcDdt
        (
            const volScalarField& alpha,
            const volScalarField& rho,
            const GeometricField<Type, fvPatchField, volMesh>& psi
        );*/

        tmp<deviceFvMatrix<Type>> fvmDdt
        (
            const deviceGeometricField<Type, fvPatchField, volMesh>&
        );

        tmp<deviceFvMatrix<Type>> fvmDdt
        (
            const dimensionedScalar&,
            const deviceGeometricField<Type, fvPatchField, volMesh>&
        );

        tmp<deviceFvMatrix<Type>> fvmDdt
        (
            const deviceVolScalarField&,
            const deviceGeometricField<Type, fvPatchField, volMesh>&
        );

        tmp<deviceFvMatrix<Type>> fvmDdt
        (
            const deviceVolScalarField& alpha,
            const deviceVolScalarField& rho,
            const deviceGeometricField<Type, fvPatchField, volMesh>& psi
        );

        typedef typename deviceDdtScheme<Type>::fluxFieldType fluxFieldType;

        /* tmp<fluxFieldType> fvcDdtUfCorr
        (
            const GeometricField<Type, fvPatchField, volMesh>& U,
            const GeometricField<Type, fvsPatchField, surfaceMesh>& Uf
        );*/

        tmp<fluxFieldType> fvcDdtPhiCorr
        (
            const deviceGeometricField<Type, fvPatchField, volMesh>& U,
            const fluxFieldType& phi
        );

        /* tmp<fluxFieldType> fvcDdtUfCorr
        (
            const volScalarField& rho,
            const GeometricField<Type, fvPatchField, volMesh>& U,
            const GeometricField<Type, fvsPatchField, surfaceMesh>& Uf
        );

        tmp<fluxFieldType> fvcDdtPhiCorr
        (
            const volScalarField& rho,
            const GeometricField<Type, fvPatchField, volMesh>& U,
            const fluxFieldType& phi
        );

        tmp<surfaceScalarField> meshPhi
        (
            const GeometricField<Type, fvPatchField, volMesh>&
        ); */
};


/* template<>
tmp<surfaceScalarField> boundedDdtScheme<scalar>::fvcDdtUfCorr
(
    const GeometricField<scalar, fvPatchField, volMesh>& U,
    const GeometricField<scalar, fvsPatchField, surfaceMesh>& Uf
);*/

template<>
tmp<deviceSurfaceScalarField> deviceBoundedDdtScheme<scalar>::fvcDdtPhiCorr
(
    const deviceVolScalarField& U,
    const deviceSurfaceScalarField& phi
);

/* template<>
tmp<surfaceScalarField> boundedDdtScheme<scalar>::fvcDdtUfCorr
(
    const volScalarField& rho,
    const volScalarField& U,
    const surfaceScalarField& Uf
);

template<>
tmp<surfaceScalarField> boundedDdtScheme<scalar>::fvcDdtPhiCorr
(
    const volScalarField& rho,
    const volScalarField& U,
    const surfaceScalarField& phi
);*/


// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

} // End namespace fv

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

} // End namespace Foam

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

#ifdef NoRepository
    #include "deviceBoundedDdtScheme.C"
#endif

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

#endif

// ************************************************************************* //

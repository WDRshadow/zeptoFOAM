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
    Foam::fv::deviceBoundedConvectionScheme

Group
    grpFvConvectionSchemes

Description
    Bounded form of the selected convection scheme.

    Boundedness is achieved by subtracting div(phi)*vf or Sp(div(phi), vf)
    which is non-conservative if div(phi) != 0 but conservative otherwise.

    Can be used for convection of bounded scalar properties in steady-state
    solvers to improve stability if insufficient convergence of the pressure
    equation causes temporary divergence of the flux field.

SourceFiles
    deviceBoundedConvectionScheme.C

\*---------------------------------------------------------------------------*/

#ifndef deviceBoundedConvectionScheme_H
#define deviceBoundedConvectionScheme_H

#include "deviceVolFieldsFwd.H"
#include "deviceConvectionScheme.H"

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

namespace Foam
{

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

namespace fv
{

/*---------------------------------------------------------------------------*\
                       Class deviceBoundedConvectionScheme Declaration
\*---------------------------------------------------------------------------*/

template<class Type>
class deviceBoundedConvectionScheme
:
    public fv::deviceConvectionScheme<Type>
{
    // Private data

        tmp<fv::deviceConvectionScheme<Type>> scheme_;


    // Private Member Functions

        //- No copy construct
        deviceBoundedConvectionScheme(const deviceBoundedConvectionScheme&) = delete;

        //- No copy assignment
        void operator=(const deviceBoundedConvectionScheme&) = delete;


public:

    //- Runtime type information
    TypeName("bounded");


    // Constructors

        //- Construct from flux and Istream
        deviceBoundedConvectionScheme
        (
            const fvMesh& mesh,
            const deviceSurfaceScalarField& faceFlux,
            Istream& is
        )
        :
            deviceConvectionScheme<Type>(mesh, faceFlux),
            scheme_
            (
                fv::deviceConvectionScheme<Type>::New(mesh, faceFlux, is)
            )
        {}


    // Member Functions

        const deviceConvectionScheme<Type>& scheme() const;

        tmp<deviceGeometricField<Type, fvsPatchField, surfaceMesh>> interpolate
        (
            const deviceSurfaceScalarField&,
            const deviceGeometricField<Type, fvPatchField, volMesh>&
        ) const;

        tmp<deviceGeometricField<Type, fvsPatchField, surfaceMesh>> flux
        (
            const deviceSurfaceScalarField&,
            const deviceGeometricField<Type, fvPatchField, volMesh>&
        ) const;

        tmp<deviceFvMatrix<Type>> fvmDiv
        (
            const deviceSurfaceScalarField&,
            const deviceGeometricField<Type, fvPatchField, volMesh>&
        ) const;

        tmp<deviceGeometricField<Type, fvPatchField, volMesh>> fvcDiv
        (
            const deviceSurfaceScalarField&,
            const deviceGeometricField<Type, fvPatchField, volMesh>&
        ) const;
};


// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

} // End namespace fv

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

} // End namespace Foam

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

#ifdef NoRepository
    #include "deviceBoundedConvectionScheme.C"
#endif

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

#endif

// ************************************************************************* //

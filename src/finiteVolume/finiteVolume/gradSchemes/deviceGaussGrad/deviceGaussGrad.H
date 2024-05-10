/*---------------------------------------------------------------------------*\
  =========                 |
  \\      /  F ield         | OpenFOAM: The Open Source CFD Toolbox
   \\    /   O peration     |
    \\  /    A nd           | www.openfoam.com
     \\/     M anipulation  |
-------------------------------------------------------------------------------
    Copyright (C) 2011-2016 OpenFOAM Foundation
    Copyright (C) 2018-2021 OpenCFD Ltd.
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
    Foam::fv::deviceGaussGrad

Group
    grpFvGradSchemes

Description
    Basic second-order gradient scheme using face-interpolation
    and Gauss' theorem.

SourceFiles
    deviceGaussGrad.C

\*---------------------------------------------------------------------------*/

#ifndef deviceGaussGrad_H
#define deviceGaussGrad_H

#include "deviceGradScheme.H"
#include "deviceSurfaceInterpolationScheme.H"
#include "deviceLinear.H"
#include "deviceGaussGradExecutor.H"

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

namespace Foam
{

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

namespace fv
{

/*---------------------------------------------------------------------------*\
                       Class deviceGaussGrad Declaration
\*---------------------------------------------------------------------------*/

template<class Type>
class deviceGaussGrad
:
    public fv::deviceGradScheme<Type>
{
    // Private Data

        //- Executor associated with deviceGaussGrad. (CPU, GPU, openMP, etc.)
        static deviceGaussGradExecutor exec_;

        //- Interpolation scheme
        tmp<deviceSurfaceInterpolationScheme<Type>> tinterpScheme_;


    // Private Member Functions

        //- No copy construct
        deviceGaussGrad(const deviceGaussGrad&) = delete;

        //- No copy assignment
        void operator=(const deviceGaussGrad&) = delete;


public:

    //- Runtime type information
    TypeName("Gauss");


    // Constructors

        //- Construct from mesh
        deviceGaussGrad(const fvMesh& mesh)
        :
            deviceGradScheme<Type>(mesh),
            tinterpScheme_(new deviceLinear<Type>(mesh))
        {}

        //- Construct from mesh and Istream
        deviceGaussGrad(const fvMesh& mesh, Istream& is)
        :
            deviceGradScheme<Type>(mesh),
            tinterpScheme_(nullptr)
        {
            if (is.eof())
            {
                tinterpScheme_ =
                    tmp<deviceSurfaceInterpolationScheme<Type>>
                    (
                        new deviceLinear<Type>(mesh)
                    );
            }
            else
            {
                tinterpScheme_ =
                    tmp<deviceSurfaceInterpolationScheme<Type>>
                    (
                        deviceSurfaceInterpolationScheme<Type>::New(mesh, is)
                    );
            }
        }


    // Member Functions

        //- Return the gradient of the given field
        //- calculated using Gauss' theorem on the given surface field
        static
        tmp
        <
            deviceGeometricField
            <typename outerProduct<vector, Type>::type, fvPatchField, volMesh>
        > gradf
        (
            const deviceGeometricField<Type, fvsPatchField, surfaceMesh>&,
            const word& name
        );

        //- Return the gradient of the given field to the gradScheme::grad
        //- for optional caching
        virtual tmp
        <
            deviceGeometricField
            <typename outerProduct<vector, Type>::type, fvPatchField, volMesh>
        > calcGrad
        (
            const deviceGeometricField<Type, fvPatchField, volMesh>& vsf,
            const word& name
        ) const;

        //- Correct the boundary values of the gradient using the patchField
        //- snGrad functions
        static void correctBoundaryConditions
        (
            const deviceGeometricField<Type, fvPatchField, volMesh>&,
            deviceGeometricField
            <typename outerProduct<vector, Type>::type, fvPatchField, volMesh>&
        );
};


// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

} // End namespace fv

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

} // End namespace Foam

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

#ifdef NoRepository
    #include "deviceGaussGrad.C"
#endif

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

#endif

// ************************************************************************* //

/*---------------------------------------------------------------------------*\
  =========                 |
  \\      /  F ield         | OpenFOAM: The Open Source CFD Toolbox
   \\    /   O peration     |
    \\  /    A nd           | www.openfoam.com
     \\/     M anipulation  |
-------------------------------------------------------------------------------
    Copyright (C) 2011 OpenFOAM Foundation
    Copyright (C) 2020-2022 OpenCFD Ltd.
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
    Foam::deviceSurfaceInterpolation

Description
    Cell to surface interpolation scheme. Included in fvMesh.

SourceFiles
    deviceSurfaceInterpolation.C

\*---------------------------------------------------------------------------*/

#ifndef Foam_deviceSurfaceInterpolation_H
#define Foam_deviceSurfaceInterpolation_H

#include "tmp.H"
#include "scalar.H"
#include "className.H"
#include "fvPatchField.H"
#include "fvsPatchField.H"
#include "volMesh.H"
#include "surfaceMesh.H"
#include "deviceVolFieldsFwd.H"
#include "deviceSurfaceFieldsFwd.H"


// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

namespace Foam
{

// Forward Declarations
class deviceMesh;


/*---------------------------------------------------------------------------*\
                    Class deviceSurfaceInterpolation Declaration
\*---------------------------------------------------------------------------*/

class deviceSurfaceInterpolation
{
    // Private Data

        // Reference to fvMesh
        const deviceMesh& mesh_;

        // Demand-driven data

            //- Linear difference weighting factors
            mutable autoPtr<deviceSurfaceScalarField> weights_;

            //- Cell-centre difference coefficients
            mutable autoPtr<deviceSurfaceScalarField> deltaCoeffs_;

            //- Cell-centre non-orthogonal difference coefficients
            mutable autoPtr<deviceSurfaceScalarField> nonOrthoDeltaCoeffs_;

            //- Non-orthogonality correction vectors
            mutable autoPtr<deviceSurfaceVectorField> nonOrthCorrectionVectors_;

            //- Non-orthogonality correction vectors
            mutable autoPtr<deviceSurfaceVectorField> delta_;

protected:

    // Protected Member Functions

        // Storage management

public:

    // Declare name of the class and its debug switch
    ClassName("deviceSurfaceInterpolation");


    // Constructors

        //- Construct given an fvMesh
        explicit deviceSurfaceInterpolation(const deviceMesh& mesh);


    //- Destructor
    virtual ~deviceSurfaceInterpolation();


    // Member Functions

        //- Return reference to linear difference weighting factors
        virtual const deviceSurfaceScalarField& weights() const;

        //- Return reference to cell-centre difference coefficients
        virtual const deviceSurfaceScalarField& deltaCoeffs() const;

        //- Return reference to cell-centre non-orthogonal difference coefficients
        virtual const deviceSurfaceScalarField& nonOrthoDeltaCoeffs() const;

        //- Return reference to non-orthogonality correction vectors
        virtual const deviceSurfaceVectorField& nonOrthCorrectionVectors() const;

        //- Return reference to non-orthogonality correction vectors
        virtual const deviceSurfaceVectorField& delta() const;

    // Storage Management

        //- Has weights
        bool hasWeights() const noexcept { return bool(weights_); }

};

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

} // End namespace Foam

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

#endif

// ************************************************************************* //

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
    Foam::fv::deviceCorrectedSnGrad

Group
    grpFvSnGradSchemes

Description
    Surface gradient scheme with non-orthogonal correction.

Usage
    Minimal example by using \c system/fvSchemes:
    \verbatim
    snGradSchemes
    {
        snGrad(<term>)       corrected;
    }
    \endverbatim

Note
  - Interpolation weighting factors (i.e. delta coefficients) are based
    on the \c nonOrthDeltaCoeffs function.

SourceFiles
    deviceCorrectedSnGrad.C

\*---------------------------------------------------------------------------*/

#ifndef deviceCorrectedSnGrad_H
#define deviceCorrectedSnGrad_H

#include "deviceSnGradScheme.H"

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

namespace Foam
{

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

namespace fv
{

/*---------------------------------------------------------------------------*\
                        Class deviceCorrectedSnGrad Declaration
\*---------------------------------------------------------------------------*/

template<template<class> class deviceField, class Type>
class deviceCorrectedSnGrad
:
    public deviceSnGradScheme<deviceField, Type>
{
    // Private Member Functions

        //- No copy assignment
        void operator=(const deviceCorrectedSnGrad&) = delete;


public:

    //- Runtime type information
    TypeName("corrected");


    // Constructors

        //- Construct from mesh
        deviceCorrectedSnGrad(const fvMesh& mesh)
        :
            deviceSnGradScheme<deviceField, Type>(mesh)
        {}

        //- Construct from mesh and data stream
        deviceCorrectedSnGrad(const fvMesh& mesh, Istream&)
        :
            deviceSnGradScheme<deviceField, Type>(mesh)
        {}


    //- Destructor
    virtual ~deviceCorrectedSnGrad() = default;


    // Member Functions

        //- Return the interpolation weighting factors for the given field
        virtual const deviceSurfaceField<deviceField, scalar>& deltaCoeffs
        (
            const deviceVolumeField<deviceField, Type>& vf
        ) const
        {
            return vf.mesh().nonOrthoDeltaCoeffs();
        }

        //- Return true if this scheme uses an explicit correction
        virtual bool corrected() const noexcept
        {
            return true;
        }

        //- Return the explicit correction to the correctedSnGrad
        //- for the given field using the gradient of the field
        tmp<deviceSurfaceField<deviceField, Type>>
        fullGradCorrection
        (
            const deviceVolumeField<deviceField, Type>& vf
        ) const;

        //- Return the explicit correction to the orthogonalSnGrad
        //- for the given field
        virtual tmp<deviceSurfaceField<deviceField, Type>>
        correction(const deviceVolumeField<deviceField, Type>&) const;
};


// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

} // End namespace fv

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

} // End namespace Foam

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

#ifdef NoRepository
    #include "deviceCorrectedSnGrad.C"
#endif

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

#endif

// ************************************************************************* //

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
    Foam::fv::deviceEulerDdtScheme

Group
    grpFvDdtSchemes

Description
    Basic first-order Euler implicit/explicit ddt using only the current and
    previous time-step values.

SourceFiles
    deviceEulerDdtScheme.C

\*---------------------------------------------------------------------------*/

#ifndef deviceEulerDdtScheme_H
#define deviceEulerDdtScheme_H

#include "deviceDdtScheme.H"

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

namespace Foam
{

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

namespace fv
{

/*---------------------------------------------------------------------------*\
                       Class deviceEulerDdtScheme Declaration
\*---------------------------------------------------------------------------*/

template<template<class> class deviceField, class Type>
class deviceEulerDdtScheme
:
    public deviceDdtScheme<deviceField, Type>
{
    // Private Member Functions

        //- No copy construct
        deviceEulerDdtScheme(const deviceEulerDdtScheme&) = delete;

        //- No copy assignment
        void operator=(const deviceEulerDdtScheme&) = delete;


public:

    //- Runtime type information
    TypeName("Euler");


    // Constructors

        //- Construct from mesh
        deviceEulerDdtScheme(const fvMesh& mesh)
        :
            deviceDdtScheme<deviceField, Type>(mesh)
        {}

        //- Construct from mesh and Istream
        deviceEulerDdtScheme(const fvMesh& mesh, Istream& is)
        :
            deviceDdtScheme<deviceField, Type>(mesh, is)
        {}


    // Member Functions

        //- Return mesh reference
        const fvMesh& mesh() const
        {
            return fv::deviceDdtScheme<deviceField, Type>::mesh();
        }

        tmp<deviceFvMatrix<deviceField, Type>> fvmDdt
        (
            const deviceVolumeField<deviceField, Type>&
        );

        typedef typename deviceDdtScheme<deviceField, Type>::fluxFieldType fluxFieldType;

        tmp<fluxFieldType> fvcDdtPhiCorr
        (
            const deviceVolumeField<deviceField, Type>& U,
            const fluxFieldType& phi
        );

};


// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

} // End namespace fv

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

} // End namespace Foam

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

#ifdef NoRepository
   #include "deviceEulerDdtScheme.C"
#endif

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

#endif

// ************************************************************************* //

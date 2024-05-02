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
    Foam::fv::deviceGaussDivScheme

Group
    grpFvDivSchemes

Description
    Basic second-order div using face-gradients and Gauss' theorem.

SourceFiles
    deviceGaussDivScheme.C

\*---------------------------------------------------------------------------*/

#ifndef deviceGaussDivScheme_H
#define deviceGaussDivScheme_H

#include "deviceDivScheme.H"

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

namespace Foam
{

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

namespace fv
{

/*---------------------------------------------------------------------------*\
                       Class deviceGaussDivScheme Declaration
\*---------------------------------------------------------------------------*/

template<class Type>
class deviceGaussDivScheme
:
    public fv::deviceDivScheme<Type>
{
    // Private Member Functions

        //- No copy construct
        deviceGaussDivScheme(const deviceGaussDivScheme&) = delete;

        //- No copy assignment
        void operator=(const deviceGaussDivScheme&) = delete;


public:

    //- Runtime type information
    TypeName("Gauss");


    // Constructors

        //- Construct null
        deviceGaussDivScheme(const fvMesh& mesh)
        :
            deviceDivScheme<Type>(mesh)
        {}

        //- Construct from Istream
        deviceGaussDivScheme(const fvMesh& mesh, Istream& is)
        :
            deviceDivScheme<Type>(mesh, is)
        {}


    // Member Functions

        tmp
        <
            deviceGeometricField
            <
                typename innerProduct<vector, Type>::type,
                fvPatchField, 
                volMesh
            >
        > fvcDiv
        (
            const deviceGeometricField<Type, fvPatchField, volMesh>&
        );
};


// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

} // End namespace fv

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

} // End namespace Foam

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

#ifdef NoRepository
    #include "deviceGaussDivScheme.C"
#endif

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

#endif

// ************************************************************************* //

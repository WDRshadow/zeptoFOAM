/*---------------------------------------------------------------------------*\
  =========                 |
  \\      /  F ield         | OpenFOAM: The Open Source CFD Toolbox
   \\    /   O peration     |
    \\  /    A nd           | www.openfoam.com
     \\/     M anipulation  |
-------------------------------------------------------------------------------
    Copyright (C) 2011-2012 OpenFOAM Foundation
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
    Foam::deviceDiagonalSolver

Group
    grpLduMatrixSolvers

Description
    Foam::deviceDiagonalSolver

SourceFiles
    deviceDiagonalSolver.C

\*---------------------------------------------------------------------------*/

#ifndef Foam_deviceDiagonalSolver_H
#define Foam_deviceDiagonalSolver_H

#include "devicelduMatrix.H"

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

namespace Foam
{

/*---------------------------------------------------------------------------*\
                       Class deviceDiagonalSolver Declaration
\*---------------------------------------------------------------------------*/


template<template<class> class deviceField>
class deviceDiagonalSolver
:
    public devicelduMatrix<deviceField>::solver
{
public:

    // Generated Methods

        //- No copy construct
        deviceDiagonalSolver(const deviceDiagonalSolver&) = delete;

        //- No copy assignment
        void operator=(const deviceDiagonalSolver&) = delete;


    //- Runtime type information
    TypeName("diagonal");


    // Constructors

        //- Construct from matrix and solver controls
        deviceDiagonalSolver
        (
            const word& fieldName,
            const devicelduMatrix<deviceField>& matrix,
            const FieldField<deviceField, scalar>& interfaceBouCoeffs,
            const FieldField<deviceField, scalar>& interfaceIntCoeffs,
            const UPtrList<const devicelduInterfaceField<deviceField>>& interfaces,
            const dictionary& solverControls
        );


    // Member Functions

        //- Read and reset the solver parameters from the given stream
        void read(const dictionary&)
        {}

        //- Solve the matrix with this solver
        solverPerformance solve
        (
            deviceField<Foam::scalar>& psi,
            const deviceField<Foam::scalar>& source,
            const direction cmpt=0
        ) const;
};


// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

} // End namespace Foam

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

#endif

// ************************************************************************* //

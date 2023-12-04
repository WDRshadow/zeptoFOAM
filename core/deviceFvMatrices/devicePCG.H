/*---------------------------------------------------------------------------*\
  =========                 |
  \\      /  F ield         | OpenFOAM: The Open Source CFD Toolbox
   \\    /   O peration     |
    \\  /    A nd           | www.openfoam.com
     \\/     M anipulation  |
-------------------------------------------------------------------------------
    Copyright (C) 2011-2012 OpenFOAM Foundation
    Copyright (C) 2019 OpenCFD Ltd.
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
    Foam::devicePCG

Group
    grpLduMatrixSolvers

Description
    Preconditioned conjugate gradient solver for symmetric lduMatrices
    using a run-time selectable preconditioner.

SourceFiles
    devicePCG.C

\*---------------------------------------------------------------------------*/

#ifndef device_PCG_H
#define device_PCG_H

#include "devicelduMatrix.H"

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

namespace Foam
{

/*---------------------------------------------------------------------------*\
                             Class devicePCG Declaration
\*---------------------------------------------------------------------------*/


template<template<class> class deviceField>
class devicePCG
:
    public devicelduMatrix<deviceField>::solver
{
    // Private Member Data

        //- Cached preconditioner
        // mutable autoPtr<lduMatrix::preconditioner> preconPtr_;


    // Private Member Functions

        //- No copy construct
        devicePCG(const devicePCG&) = delete;

        //- No copy assignment
        void operator=(const devicePCG&) = delete;


public:

    //- Runtime type information
    TypeName("PCG");


    // Constructors

        //- Construct from matrix components and solver controls
        devicePCG
        (
            const word& fieldName,
            const devicelduMatrix<deviceField>& matrix,
            // const FieldField<Field, scalar>& interfaceBouCoeffs,
            // const FieldField<Field, scalar>& interfaceIntCoeffs,
            // const lduInterfaceFieldPtrsList& interfaces,
            const dictionary& solverControls
        );


    //- Destructor
    virtual ~devicePCG() = default;


    // Member Functions

        //- Solve the matrix with this solver
        /*virtual solverPerformance scalarSolve
        (
            solveScalarField& psi,
            const solveScalarField& source,
            const direction cmpt=0
        ) const; */

        //- Solve the matrix with this solver
        virtual solverPerformance solve
        (
	     deviceField<Foam::scalar>& psi,
             const deviceField<Foam::scalar>& source,
             const direction cmpt=0
        ) const;

	//- Solve with nothing
        virtual solverPerformance solve
        (
             const direction cmpt=0
        ) const;
};


// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

} // End namespace Foam

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

#endif

// ************************************************************************* //

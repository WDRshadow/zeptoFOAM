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
    Foam::deviceCuPCG

Group
    grpLduMatrixSolvers

Description
    PCG solver that uses cusparse library for matrix operations.

SourceFiles
    deviceCuPCG.C

\*---------------------------------------------------------------------------*/

#ifdef have_cuda

#ifndef device_cuPCG_H
#define device_cuPCG_H

#include "devicelduMatrix.H"
#include "deviceField.H"

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

namespace Foam
{

/*---------------------------------------------------------------------------*\
                             Class deviceAmgX Declaration
\*---------------------------------------------------------------------------*/


class deviceCuPCG
:
    public devicelduMatrix<cudaField>::solver
{
    // Private Data

        //- Equation name for solver context
        word eqName_;


    // Private Member Data

        //- Cached preconditioner
        mutable autoPtr<typename devicelduMatrix<cudaField>::preconditioner> preconPtr_;

    // Private Member Functions

        //- No copy construct
        deviceCuPCG(const deviceCuPCG&) = delete;

        //- No copy assignment
        void operator=(const deviceCuPCG&) = delete;


public:

    //- Runtime type information
    TypeName("cuPCG");


    // Constructors

        //- Construct from matrix components and solver controls
        deviceCuPCG
        (
            const word& fieldName,
            const devicelduMatrix<cudaField>& matrix,
            const FieldField<cudaField, scalar>& interfaceBouCoeffs,
            const FieldField<cudaField, scalar>& interfaceIntCoeffs,
            const UPtrList<const devicelduInterfaceField<cudaField>>& interfaces,
            const dictionary& solverControls
        );


    //- Destructor
        virtual ~deviceCuPCG() = default;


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
            cudaField<Foam::scalar>& psi,
            const cudaField<Foam::scalar>& source,
            const direction cmpt=0
        ) const;

};


// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

} // End namespace Foam

#endif

#endif //endif of have_cuda

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //



// ************************************************************************* //

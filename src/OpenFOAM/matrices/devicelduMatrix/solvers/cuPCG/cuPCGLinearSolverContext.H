/*---------------------------------------------------------------------------*\
  =========                 |
  \\      /  F ield         | OpenFOAM: The Open Source CFD Toolbox
   \\    /   O peration     |
    \\  /    A nd           | www.openfoam.com
     \\/     M anipulation  |
-------------------------------------------------------------------------------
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
    Foam::cuPCGLinearSolverContext

Description
    A struct containing a cuPCG solver for each equation to be solved

SourceFiles
    cuPCGLinearSolverContext.C

\*---------------------------------------------------------------------------*/

#ifndef cuPCGFoamLinearSolverContext_H
#define cuPCGFoamLinearSolverContext_H

#include "linearSolverContext.H"
#include "uncollatedFileOperation.H"
#include "deviceCsrMatrix.H"
#include "devicelduMatrix.H"
#include "cuPCGSolver.H"

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

namespace Foam
{

// Forward Declarations
template<template<class> class deviceField>
class cuPCGLinearSolverContext;

/*---------------------------------------------------------------------------*\
                     Class cuPCGLinearSolverContext Declaration
\*---------------------------------------------------------------------------*/

template<template<class> class deviceField>
class cuPCGLinearSolverContext
:
    public linearSolverContext
{
    // Private Data

    bool loaded_;

public:

    //- Runtime information
        TypeName("cuPCGLinearSolverContext");

    // Public Members

        cuPCGSolver<deviceField> cupcg;
        deviceCsrMatrix<deviceField> Amat;

        static const word packageName;


    // Constructors

        cuPCGLinearSolverContext(const word eqName, const dictionary& solverDict)
        :
            linearSolverContext(eqName),
            loaded_(false)
        {
            cupcg.initialize(); 

            Info << "Initializing context cuPCG-" << eqName << nl;
            loaded_ = 1;
        }

        cuPCGLinearSolverContext(const word eqName, const fileName& optionsFile)
        :
            linearSolverContext(eqName),
            loaded_(false)
        {
            Info << "Error: cuPCG-" << eqName << " cannot be initialized with configuration file" << nl;
            loaded_ = 0;
        }

    //- Destructor
        virtual ~cuPCGLinearSolverContext()
        {
            if (loaded_ > 0)
            {
                Info<< "Finalizing cuPCG-" << eqName << nl;
                cupcg.finalize();
                // Amat.finalize();
                loaded_ = 0;
            }
            else if (!loaded_)
            {
                Info<< "cuPCG-" << eqName << " already finalized" << nl;
            }
        }


    // Member Functions

        bool loaded() const
        {
            return loaded_;
        }
};

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

} // End namespace Foam

#endif

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //


// ************************************************************************* //

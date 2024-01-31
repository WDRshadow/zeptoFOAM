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
    Foam::AmgXLinearSolverContext

Description
    A struct containing a AmgX solver for each equation to be solved

SourceFiles
    AmgXLinearSolverContext.C

\*---------------------------------------------------------------------------*/

#ifdef have_amgx

#ifndef AmgXFoamLinearSolverContext_H
#define AmgXFoamLinearSolverContext_H

#include "linearSolverContext.H"
#include "uncollatedFileOperation.H"
#include "deviceCsrMatrix.H"
#include "devicelduMatrix.H"
#include "AmgXSolver.H"

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

namespace Foam
{

// Forward Declarations
template<template<class> class deviceField>
class AmgXLinearSolverContext;

/*---------------------------------------------------------------------------*\
                     Class AmgXLinearSolverContext Declaration
\*---------------------------------------------------------------------------*/

template<template<class> class deviceField>
class AmgXLinearSolverContext
:
    public linearSolverContext
{
    // Private Data

    bool loaded_;

    // Private member function
    
    //- Concatenation of AmgX setting in a configuration string
    string writeConfigurationString(const dictionary configDict)
    {
        OStringStream configStream;

        word solverName = configDict.getOrDefault<word>("amgxSolver", "NOSOLVER");

        configStream << "config_version=2,"
            << "solver=" << solverName << ","
            << "print_solve_stats=1,"
            << "obtain_timings=1,"
            << "max_iters=" << configDict.getOrDefault("maxIter", 1) << ","
            << "monitor_residual=1,"
            << "store_res_history=1,"
            << "convergence=ABSOLUTE,"
            << "tolerance=" << configDict.getOrDefault("tolerance", 1) << ","
            << "norm=L1_SCALED,";
        if(solverName == "AMG")
        {
            configStream << "max_levels=" << configDict.getOrDefault("maxlevel", 10) << ","
                << "cycle=" << configDict.getOrDefault<word>("cycle", "V") << ","
                << "postsweeps=" << configDict.getOrDefault("preSweeps", 0) << ","
                << "postsweeps=" << configDict.getOrDefault("postSweeps", 0) << ","
                << "aggressive_levels=" << configDict.getOrDefault("aggressiveLevel", 2) << ","
                << "interpolator=" << configDict.getOrDefault<word>("interpolator", "NOSOLVER") << ",";
        }

        word precondName = configDict.getOrDefault<word>("preconditioner", "NOSOLVER");
            
        configStream  << "preconditioner(prec)=" << precondName << ",";

        if(configDict.found("preconditioner"))
        {
            
            configStream << "prec:max_iters=" << configDict.getOrDefault("preconditionerMaxIter", 1) << ",";

            if(precondName == "AMG")
            {
                configStream << "prec:max_levels=" << configDict.getOrDefault("maxlevel", 10) << ","
                    << "prec:cycle=" << configDict.getOrDefault<word>("cycle", "V") << ","
                    << "prec:postsweeps=" << configDict.getOrDefault("preSweeps", 0) << ","
                    << "prec:postsweeps=" << configDict.getOrDefault("postSweeps", 0) << ","
                    << "prec:aggressive_levels=" << configDict.getOrDefault("aggressiveLevel", 2) << ","
                    << "prec:interpolator=" << configDict.getOrDefault<word>("interpolator", "NOSOLVER") << ",";
            }
        }

        if(configDict.found("smoother"))
        {
            configStream  << "smoother(smooth)=" << configDict.getOrDefault<word>("smoother", "NOSOLVER") << ",";
        }
        
        //configStream.print(Info);

        return configStream.str();
    }

public:

    //- Runtime information
        TypeName("AmgXLinearSolverContext");

    // Public Members

        AmgXSolver<deviceField> amgx;
        deviceCsrMatrix<deviceField> Amat;

        static const word packageName;


    // Constructors

        AmgXLinearSolverContext(const word eqName, const fileName& optionsFile)
        :
            linearSolverContext(eqName),
            loaded_(false)
        {
            int err = 0;

            //std::string optionsFile = "system/" + eqName + "_AmgXconfig";
            word mode = "dDDI";

            if (isFile(optionsFile))
            {
                // AMGx initialize
                amgx.initialize(mode, optionsFile); /*PETSC_COMM_WORLD, "dDDI", optionsFile*/
                // MPI_Barrier(PETSC_COMM_WORLD);
            }
            else
            {
                // AMGx initialize no arguments
                err = 1;
                loaded_ = 0;
                Info<< "Error: AmgX-" << eqName << " cannot be initialized without a valid config file" << nl;
                Info<< optionsFile << " cannot be found" << nl;
            }

            if (!err)
            {
                Info<< "Initializing AmgX-" << eqName << nl;
                loaded_ = 1;
            }
            else
            {
                Info<< "Could not initialize AmgX-" << eqName << nl;
            }
        }

        AmgXLinearSolverContext(const word eqName, const dictionary solverDict)
        :
            linearSolverContext(eqName),
            loaded_(false)
        {
            word mode = "dDDI";

            string configStr = writeConfigurationString(solverDict);
            
            amgx.initialize(mode, configStr); /*PETSC_COMM_WORLD, "dDDI", optionsFile*/

            Info<< "Initializing AmgX-" << eqName << nl;
            loaded_ = 1;
        }

    //- Destructor
        virtual ~AmgXLinearSolverContext()
        {
            if (loaded_ > 0)
            {
                Info<< "Finalizing AmgX-" << eqName << nl;
                amgx.finalize();
                // Amat.finalise();
                loaded_ = 0;
            }
            else if (!loaded_)
            {
                Info<< "AmgX-" << eqName << " already finalized" << nl;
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

#endif

// ************************************************************************* //

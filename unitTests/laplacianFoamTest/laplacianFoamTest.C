/*---------------------------------------------------------------------------*\
  =========                 |
  \\      /  F ield         | OpenFOAM: The Open Source CFD Toolbox
   \\    /   O peration     |
    \\  /    A nd           | www.openfoam.com
     \\/     M anipulation  |
-------------------------------------------------------------------------------
    Copyright (C) 2011-2017 OpenFOAM Foundation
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

Application
    laplacianFoamTest

Group
    unitTests

Description
    Unit test to verify laplacianFoamTest and divergence implementation in zeptoFOAM and
    check performances.

\*---------------------------------------------------------------------------*/

#include "fvCFD.H"
#include "simpleControl.H"
#include "fvOptions.H"

#include "zeptoFoamInit.H"
#include "deviceMesh.H"
#include "deviceGeometricField.H"
#include "deviceFvMatrix.H"
#include "deviceFvMatricesFwd.H"
#include "devicefvm.H"
#include "devicefvc.H"
#include "deviceCsrMatrix.H"

#include "timer.H"
#include <cmath>

#ifdef have_cuda
#include <nvtx3/nvToolsExt.h>
#define pushProf(Name) nvtxRangePush(Name);
#define popProf nvtxRangePop();
#else
#define pushProf(Name)
#define popProf
#endif

#include "unitTestTools.H"
#include "IFstream.H"

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

int main(int argc, char *argv[])
{
    bool verbose;
    bool amgxTest;
    checkVerbosity(argc, argv, verbose, amgxTest);

    argList::addNote
    (
        "Laplace equation solver for a scalar quantity."
    );

    // #include "postProcess.H"

    #include "addCheckCaseOptions.H"
    #include "setRootCaseLists.H"
    #include "createTime.H"
    #include "createMesh.H"

    simpleControl simple(mesh);

    #include "createFields.H"

    // * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

    // Compute memory pool required size
    uint64_t bytesRequired = std::min(131072 + 2048LLU*mesh.nCells(), 60129542144ULL);

    InfoIfVerbose << "Creating device memory pool" << nl << nl;
    zeptoFoamInit zeptoFoamCore(bytesRequired);
    MemoryPool* devPool = zeptoFoamCore.device_pool();

    InfoIfVerbose << "Copying mesh..." << nl << nl;
    deviceMesh devMesh(mesh);

    InfoIfVerbose << "Copying Temperature field..." << nl << nl;
    deviceVolScalarField devT("T", devMesh, T);

    InfoIfVerbose << "Copying Diffusivity field..." << nl << nl;
    deviceVolScalarField devDT("DT", devMesh, diffusivity);

    InfoIfVerbose<< "\nStarting time loop\n" << endl;

    // ------------------------------------------------
    // Compare T Field before solution
    InfoIfVerbose << "T Field before solution" << nl << nl;
    compareDeviceVolumeFields<scalar>(T, devT, verbose, true);
    InfoIfVerbose << nl;

    while (simple.loop())
    {
        InfoIfVerbose<< "Time = " << runTime.timeName() << nl << endl;

        // ------------------------------------------------
        // Initialize linear system
        fvScalarMatrix TEqn
        (
            fvm::ddt(T) - fvm::laplacian(DT, T)
            ==
            fvOptions(T)
        );
        deviceFvScalarMatrix devTEqn
        (
            devicefvm::ddt<scalar>(devT) -
            devicefvm::laplacian<scalar, scalar>(devDT, devT)
        );

        // ------------------------------------------------
        // Compare matrices
        InfoIfVerbose << "T linear system matrices:" << nl << nl;
        compareFvMatrices<scalar>(TEqn, devTEqn, verbose);
        InfoIfVerbose << nl;

        // ------------------------------------------------
        // Solve linear systems
        SolverPerformance<scalar> sp;
        SolverPerformance<scalar> devSp;
        if (amgxTest)
        {
            dictionary testDict(IFstream("system/AmgXUnitTestDict", IOstreamOption::ASCII)());
            dictionary& AXutGAMG = *testDict.findDict("AXutGAMG");
            dictionary& AXutAmgX = *testDict.findDict("AXutAmgX");

            sp = TEqn.solve(AXutGAMG);
            devSp = devTEqn.solve(AXutAmgX);
        }
        else
        {
            sp = TEqn.solve();
            devSp = devTEqn.solve();
        }

        // ------------------------------------------------
        // Compare Residuals
        scalar scalingFactor = cmpScalingFactor(devTEqn);
        printfIfVerbose("    At iteration %d (process %d) T has scaling factor: %23.16e\n",
                        T.timeIndex(), (UPstream::myProcNo()+1), scalingFactor);
        scalar initialResidualError = std::abs(sp.initialResidual()-devSp.initialResidual());
        printfIfVerbose("    FOAM initial residual   : %23.16e\n    Device initial residual : %23.16e\n    Difference              : %23.16e\n",
            sp.initialResidual(), devSp.initialResidual(), initialResidualError);
        Info << "\tInitial residual test for iteration " << T.timeIndex() << ": "
             << testPassedWord(scalingFactor*initialResidualError, scalingFactor*sp.initialResidual(),
                                scalingFactor*devSp.initialResidual(), 1.0 / (1<<29)) << nl << nl;
        scalar finalResidualError = std::abs(sp.finalResidual()-devSp.finalResidual());
        printfIfVerbose("    FOAM final residual   : %23.16e\n    Device final residual : %23.16e\n    Difference            : %23.16e\n",
            sp.finalResidual(), devSp.finalResidual(), finalResidualError);
        Info << "\tFinal residual test for iteration " << T.timeIndex() << ": "
             << testPassedWord(scalingFactor*finalResidualError, scalingFactor*sp.initialResidual(),
                                scalingFactor*devSp.initialResidual(), 1.0 / (1<<29)) << nl << nl;

        // ------------------------------------------------
        // Compare T Field after solution
        InfoIfVerbose << "T Field after iteration " << T.timeIndex() << ": " << nl << nl;
        compareDeviceVolumeFields<scalar>(T, devT, verbose, true);
        InfoIfVerbose << nl;

        // runTime.write();
        InfoIfVerbose << "device Pool occupancy: " << devPool->occupancy() << nl << nl;
        // runTime.printExecutionTime(Info);
    }

    Info << "device Pool Max Occupancy: "; printf("%llu", devPool->maxOccupancy());
    Info << " / "; printf("%llu", devPool->size()); Info << " [bytes]" << nl << nl;

    InfoIfVerbose << "End\n" << endl;

    return 0;
}

// ************************************************************************* //

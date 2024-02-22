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
#include "deviceVolumeField.H"
#include "deviceSurfaceField.H"
#include "deviceFvMatrix.H"
#include "deviceFvMatricesFwd.H"
#include "devicefvm.H"
#include "devicefvc.H"
#include "deviceCsrMatrix.H"

#include "timer.H"
#include "kernels.H"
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

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

int main(int argc, char *argv[])
{
    bool verbose = checkVerbosity(argc, argv);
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
    uint64 bytesRequired = 131072 + 1024 * uint64(mesh.nCells());

    InfoIfVerbose << "Creating device memory pool" << nl << nl;
    zeptoFoamInit zeptoFoamCore(bytesRequired);
    deviceMemoryPool* devPool = zeptoFoamCore.device_pool();

    InfoIfVerbose << "Copying mesh..." << nl << nl;
    deviceMesh<deviceField> devMesh(mesh);

    InfoIfVerbose << "Copying Temperature field..." << nl << nl;
    deviceVolumeField<deviceField, scalar> devT("T", devMesh, T);

    InfoIfVerbose << "Copying Diffusivity field..." << nl << nl;
    deviceVolumeField<deviceField, scalar> devDT("DT", devMesh, diffusivity);

    InfoIfVerbose<< "\nStarting time loop\n" << endl;

    while (simple.loop())
    {
        InfoIfVerbose<< "Time = " << runTime.timeName() << nl << endl;

        // ------------------------------------------------
        // Solve FOAM iteration
        fvScalarMatrix TEqn
        (
            fvm::ddt(T) - fvm::laplacian(DT, T)
            ==
            fvOptions(T)
        );
        auto sp = TEqn.solve();

        // ------------------------------------------------
        // Solve iteration on device
        deviceFvMatrix<deviceField, scalar> devTEqn
        (
            devicefvm::ddt<deviceField, scalar>(devT) -
            devicefvm::laplacian<deviceField, scalar, scalar>(devDT, devT)
        );
        auto devSp = devTEqn.solve();

        // ------------------------------------------------
        // Compare results
        scalar initialResidualError = std::abs(sp.initialResidual()-devSp.initialResidual());
        printfIfVerbose("FOAM initial residual   : %23.16e\nDevice initial residual : %23.16e\nDifference              : %23.16e\n",
            sp.initialResidual(), devSp.initialResidual(), initialResidualError);
        Info << "\tInitial residual test for iteration " << T.timeIndex() << ": "
             << testPassedWord(initialResidualError, sp.initialResidual(), devSp.initialResidual(), 1.0 / (1<<29)) << nl << nl;

        // Error estimate (internal)
        scalar* checkSclPtr;
        scalar  fldError = 0;
        scalar  hstL2Norm = 0;
        scalar  devL2Norm = 0;
        InfoIfVerbose << "\tChecking T internal field at iteration " << T.timeIndex() << ": " << nl;
        checkSclPtr = new scalar[devMesh.nCells()];
        devT.internalField().copyOut(checkSclPtr);
        for (label celli = 0; celli < devMesh.nCells(); ++celli)
        {
            fldError  += std::abs(checkSclPtr[celli] - T[celli]);
            hstL2Norm += std::abs(T[celli]);
            devL2Norm += std::abs(checkSclPtr[celli]);
        }
        printfIfVerbose("\t\t OpenFOAM T (L1 Norm): %23.16e\n", hstL2Norm);
        printfIfVerbose("\t\tzeptoFOAM T (L1 Norm): %23.16e\n", devL2Norm);
        printfIfVerbose("\t\tTotal error (L1 Norm): %23.16e\n", fldError);
        Info << "\tT internal field test for iteration " << T.timeIndex() << ": "
             << testPassedWord(fldError, hstL2Norm, devL2Norm, 1.0 / (1<<29)) << nl << nl;
        delete [] checkSclPtr;

        // Error estimate (patches)
        for (label patchi = 0; patchi < T.boundaryField().size(); ++patchi)
        {
            fldError  = 0;
            hstL2Norm = 0;
            devL2Norm = 0;
            InfoIfVerbose << "\tChecking T patch " << patchi << " at iteration " << T.timeIndex() << ": " << nl;
            checkSclPtr = new scalar[T.boundaryField()[patchi].size()];
            devT.boundaryField()[patchi].copyOut(checkSclPtr);
            for (label facei = 0; facei < T.boundaryField()[patchi].size(); ++facei)
            {
                fldError  += std::abs(checkSclPtr[facei] - T.boundaryField()[patchi].cdata()[facei]);
                hstL2Norm += std::abs(T.boundaryField()[patchi].cdata()[facei]);
                devL2Norm += std::abs(checkSclPtr[facei]);
            }
            printfIfVerbose("\t\t OpenFOAM T (L1 Norm): %23.16e\n", hstL2Norm);
            printfIfVerbose("\t\tzeptoFOAM T (L1 Norm): %23.16e\n", devL2Norm);
            printfIfVerbose("\t\tTotal error (L1 Norm): %23.16e\n", fldError);
            Info << "\tT patch " << patchi << " test for iteration " << T.timeIndex() << ": "
                 << testPassedWord(fldError, hstL2Norm, devL2Norm, 1.0 / (1<<29)) << nl << nl;
            delete [] checkSclPtr;
        }
        InfoIfVerbose << nl;

        scalar finalResidualError = std::abs(sp.finalResidual()-devSp.finalResidual());
        printfIfVerbose("FOAM final residual   : %23.16e\nDevice final residual : %23.16e\nDifference            : %23.16e\n",
            sp.finalResidual(), devSp.finalResidual(), finalResidualError);
        Info << "\tFinal residual test for iteration " << T.timeIndex() << ": "
             << testPassedWord(finalResidualError, sp.initialResidual(), devSp.initialResidual(), 1.0 / (1<<29)) << nl << nl;

        // runTime.write();
        // Info << "device Pool occupancy: " << devPool->occupancy() << nl << nl;
        // runTime.printExecutionTime(Info);
    }

    InfoIfVerbose << "device Pool Max Occupancy: " << static_cast<label>(devPool->maxOccupancy())
         << " / " << static_cast<label>(devPool->size()) << " [bytes]" << nl << nl;
    InfoIfVerbose << "End\n" << endl;

    return 0;
}

// ************************************************************************* //

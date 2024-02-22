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
    gradient

Group
    unitTests

Description
    Unit test to verify gradient and divergence implementation in zeptoFOAM and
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
    #include "addCheckCaseOptions.H"
    #include "setRootCaseLists.H"
    #include "createTime.H"
    #include "createMesh.H"

    bool runDivTest  = true;

    #include "createFields.H"

    // * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

    // Compute memory pool required size
    uint64 bytesRequired = 1024 * mesh.nCells();

    InfoIfVerbose << "Creating timer" << nl << nl;
    timer timer_;
    scalar timeElapsed;

    InfoIfVerbose << "Creating device memory pool" << nl;
    zeptoFoamInit zeptoFoamCore(bytesRequired);
    deviceMemoryPool* devPool = zeptoFoamCore.device_pool();

    InfoIfVerbose << "Copying mesh..." << nl;
    deviceMesh<deviceField> devMesh(mesh);

    InfoIfVerbose << "Copying Temperature field..." << nl << nl;
    deviceVolumeField<deviceField, scalar> devT("T", devMesh, T);

    // --------------------------------------------------------
    // Gradient

    // OpenFOAM
    InfoIfVerbose << "Computing gradient (OpenFOAM)" << nl;
    timer_.tic();
    pushProf("Gradient computation (FOAM)")
    tmp<volVectorField> gradT
    (
        fvc::grad<scalar>(T)
    );
    popProf
    timeElapsed = timer_.toc();
    InfoIfVerbose << nl << "Time elapsed: " << timeElapsed << " [s]." << nl << nl;

    // zeptoFOAM
    InfoIfVerbose << "Computing gradient on device..." << nl;
    timer_.tic();
    pushProf("Gradient Computation (CUDA)")
    tmp<deviceVolumeField<deviceField, vector>> devGradT
    (
        devicefvc::grad<deviceField, scalar>(devT)
    );
    deviceSynchronize();
    popProf
    timeElapsed = timer_.toc();
    InfoIfVerbose << nl << "Time elapsed: " << timeElapsed << " [s]." << nl << nl;

    // Error estimate (internal)
    vector* checkVecPtr;
    scalar* checkSclPtr;
    scalar  gradError = 0;
    scalar  hstL2Norm = 0;
    scalar  devL2Norm = 0;
    InfoIfVerbose << "Checking gradient internal field:" << nl;
    checkVecPtr = new vector[devMesh.nCells()];
    devGradT().internalField().copyOut(checkVecPtr);
    for (label celli = 0; celli < devMesh.nCells(); ++celli)
    {
        scalar tmpVal1 = 0;
        scalar tmpVal2 = 0;
        scalar tmpVal3 = 0;
        for (label cmpt = 0; cmpt < 3; ++cmpt)
        {
            tmpVal1 += std::pow(checkVecPtr[celli][cmpt] - gradT()[celli][cmpt], 2);
            tmpVal2 += std::pow(checkVecPtr[celli][cmpt], 2);
            tmpVal3 += std::pow(gradT()[celli][cmpt], 2);
        }
        gradError += std::sqrt(tmpVal1);
        hstL2Norm += std::sqrt(tmpVal3);
        devL2Norm += std::sqrt(tmpVal2);
    }
    printfIfVerbose("\t OpenFOAM gradient (L1 Norm): %23.16e\n", hstL2Norm);
    printfIfVerbose("\tzeptoFOAM gradient (L1 Norm): %23.16e\n", devL2Norm);
    printfIfVerbose("\tTotal error        (L1 Norm): %23.16e\n", gradError);
    Info << "\tGradient internal field test: " << testPassedWord(gradError, hstL2Norm, devL2Norm) << nl << nl;
    delete [] checkVecPtr;

    // Error estimate (patches)
    for (label patchi = 0; patchi < devGradT().boundaryField().numPatches(); ++patchi)
    {
        gradError = 0;
        hstL2Norm = 0;
        devL2Norm = 0;
        InfoIfVerbose << "Checking gradient patch " << patchi << ":" << nl;
        checkVecPtr = new vector[devGradT().boundaryField()[patchi].size()];
        devGradT().boundaryField()[patchi].copyOut(checkVecPtr);
        for (label facei = 0; facei < devGradT().boundaryField()[patchi].size(); ++facei)
        {
            scalar tmpVal1 = 0;
            scalar tmpVal2 = 0;
            scalar tmpVal3 = 0;
            for (label cmpt = 0; cmpt < 3; ++cmpt)
            {
                tmpVal1 += std::pow(checkVecPtr[facei][cmpt] - gradT().boundaryField()[patchi].cdata()[facei][cmpt], 2);
                tmpVal2 += std::pow(checkVecPtr[facei][cmpt], 2);
                tmpVal3 += std::pow(gradT().boundaryField()[patchi].cdata()[facei][cmpt], 2);
            }
            gradError += std::sqrt(tmpVal1);
            hstL2Norm += std::sqrt(tmpVal3);
            devL2Norm += std::sqrt(tmpVal2);
        }
        printfIfVerbose("\t OpenFOAM gradient (L1 Norm): %23.16e\n", hstL2Norm);
        printfIfVerbose("\tzeptoFOAM gradient (L1 Norm): %23.16e\n", devL2Norm);
        printfIfVerbose("\tTotal error        (L1 Norm): %23.16e\n", gradError);
        Info << "\tGradient patch " << patchi << " test: " << testPassedWord(gradError, hstL2Norm, devL2Norm) << nl << nl;
        delete [] checkVecPtr;
    }
    InfoIfVerbose << nl;


    // --------------------------------------------------------
    // Divergence

    if (runDivTest)
    {

        // OpenFOAM
        InfoIfVerbose << "Computing divergence (OpenFOAM)" << nl;
        timer_.tic();
        pushProf("Divergence computation (FOAM)")
        tmp<volScalarField> laplacianT
        (
            fvc::div<vector>(gradT)
        );
        popProf
        timeElapsed = timer_.toc();
        InfoIfVerbose << nl << "Time elapsed: " << timeElapsed << " [s]." << nl << nl;

        // zeptoFOAM
        InfoIfVerbose << "Computing divergence on device..." << nl;
        timer_.tic();
        pushProf("Divergence computation (CUDA)")
        tmp<deviceVolumeField<deviceField, scalar>> devLaplacianT
        (
            devicefvc::div<deviceField, vector>(devGradT)
        );
        deviceSynchronize();
        popProf
        timeElapsed = timer_.toc();
        InfoIfVerbose << nl << "Time elapsed: " << timeElapsed << " [s]." << nl << nl;

        // Error estimate (internal)
        scalar  divError  = 0;
        hstL2Norm = 0;
        devL2Norm = 0;
        InfoIfVerbose << "Checking divergence internal field:" << nl;
        checkSclPtr = new scalar[devMesh.nCells()];
        devLaplacianT().internalField().copyOut(checkSclPtr);
        for (label celli = 0; celli < devMesh.nCells(); ++celli)
        {
            divError  += std::abs(checkSclPtr[celli] - laplacianT()[celli]);
            hstL2Norm += std::abs(laplacianT()[celli]);
            devL2Norm += std::abs(checkSclPtr[celli]);
        }
        printfIfVerbose("\t OpenFOAM divergence (L1 Norm): %23.16e\n", hstL2Norm);
        printfIfVerbose("\tzeptoFOAM divergence (L1 Norm): %23.16e\n", devL2Norm);
        printfIfVerbose("\tTotal error          (L1 Norm): %23.16e\n", divError);
        Info << "\tDivergence internal field test: " << testPassedWord(divError, hstL2Norm, devL2Norm) << nl << nl;
        delete [] checkSclPtr;

        // Error estimate (patches)
        for (label patchi = 0; patchi < devLaplacianT().boundaryField().numPatches(); ++patchi)
        {
            divError  = 0;
            hstL2Norm = 0;
            devL2Norm = 0;
            InfoIfVerbose << "Checking divergence patch " << patchi << ":" << nl;
            checkSclPtr = new scalar[devLaplacianT().boundaryField()[patchi].size()];
            devLaplacianT().boundaryField()[patchi].copyOut(checkSclPtr);
            for (label facei = 0; facei < devLaplacianT().boundaryField()[patchi].size(); ++facei)
            {
                divError  += std::abs(checkSclPtr[facei] - laplacianT().boundaryField()[patchi].cdata()[facei]);
                hstL2Norm += std::abs(laplacianT().boundaryField()[patchi].cdata()[facei]);
                devL2Norm += std::abs(checkSclPtr[facei]);
            }
            printfIfVerbose("\t OpenFOAM divergence (L1 Norm): %23.16e\n", hstL2Norm);
            printfIfVerbose("\tzeptoFOAM divergence (L1 Norm): %23.16e\n", devL2Norm);
            printfIfVerbose("\tTotal error          (L1 Norm): %23.16e\n", divError);
            Info << "\tDivergence patch " << patchi << " test: " << testPassedWord(divError, hstL2Norm, devL2Norm) << nl << nl;
            delete [] checkSclPtr;
        }
        InfoIfVerbose << nl;
    }


    InfoIfVerbose << "device Pool Max Occupancy: " << static_cast<label>(devPool->maxOccupancy())
          << " / " << static_cast<label>(devPool->size()) << " [bytes]" << nl << nl;
    InfoIfVerbose << "End\n" << endl;

    return 0;
}

// ************************************************************************* //

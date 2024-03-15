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
    fixedSizeMemoryPool* devPool = zeptoFoamCore.device_pool();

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

    // Error estimate (gradient)
    InfoIfVerbose << "Checking error on grad(T): " << nl << nl;
    compareDeviceVolumeFields<deviceField, vector>(gradT, devGradT, verbose);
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

        // Error estimate (divergence)
        InfoIfVerbose << "Checking error on div(grad(T)): " << nl << nl;
        compareDeviceVolumeFields<deviceField, scalar>(laplacianT, devLaplacianT, verbose);
        InfoIfVerbose << nl;

    }

    InfoIfVerbose << "device Pool Max Occupancy: " << static_cast<label>(devPool->maxOccupancy())
          << " / " << static_cast<label>(devPool->size()) << " [bytes]" << nl << nl;
    InfoIfVerbose << "End\n" << endl;

    return 0;
}

// ************************************************************************* //

/*---------------------------------------------------------------------------*\
-------------------------------------------------------------------------------
    Copyright (C) 2023-2024 CINECA
-------------------------------------------------------------------------------
License
    This file is part of zeptoFOAM.

    zeptoFOAM is free software: you can redistribute it and/or modify
    it under the terms of the GNU General Public License as published by
    the Free Software Foundation, either version 3 of the License, or
    (at your option) any later version.

    zeptoFOAM is distributed in the hope that it will be useful, but
    WITHOUT ANY WARRANTY; without even the implied warranty of MERCHANTABILITY
    or FITNESS FOR A PARTICULAR PURPOSE.  See the GNU General Public License
    for more details.

    You should have received a copy of the GNU General Public License
    along with zeptoFOAM.
    If not, see <http://www.gnu.org/licenses/>.

Application
    gradMag

Group
    unitTests

Description
    Unit test to verify mag implementation for deviceField class using
    gradients.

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
#include "deviceField.H"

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

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

int main(int argc, char *argv[])
{
    bool verbose;
    bool amgxTest;
    checkVerbosity(argc, argv, verbose, amgxTest);

    #include "addCheckCaseOptions.H"
    #include "setRootCaseLists.H"
    #include "createTime.H"
    #include "createMesh.H"

    #include "createFields.H"

    // * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

    // Compute memory pool required size
    uint64_t bytesRequired = std::min(131072 + 2048LLU*mesh.nCells(), 60129542144ULL);

    InfoIfVerbose << "Creating timer" << nl << nl;
    timer timer_;
    scalar timeElapsed;

    InfoIfVerbose << "Creating device memory pool" << nl;
    zeptoFoamInit zeptoFoamCore(bytesRequired);
    MemoryPool* devPool = zeptoFoamCore.device_pool();

    InfoIfVerbose << "Copying mesh..." << nl;
    deviceMesh devMesh(mesh);

    InfoIfVerbose << "Copying Temperature field..." << nl << nl;
    deviceVolScalarField devT("T", devMesh, T);

    // --------------------------------------------------------
    // Gradient

    // OpenFOAM gradient (vector)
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

    // zeptoFOAM gradient (vector)
    InfoIfVerbose << "Computing gradient on device..." << nl;
    timer_.tic();
    pushProf("Gradient Computation (CUDA)")
    tmp<deviceVolVectorField> devGradT
    (
        devicefvc::grad<scalar>(devT)
    );
    popProf
    timeElapsed = timer_.toc();
    InfoIfVerbose << nl << "Time elapsed: " << timeElapsed << " [s]." << nl << nl;

    // Error estimate (gradient)
    InfoIfVerbose << "Checking error on grad(T): " << nl << nl;
    compareDeviceVolumeFields<vector>(gradT, devGradT, verbose);
    InfoIfVerbose << nl;

    // --------------------------------------------------------
    // Gradient of gradient

    // OpenFOAM gradient of gradient (tensor)
    InfoIfVerbose << "Computing gradient of gradient (OpenFOAM)" << nl;
    timer_.tic();
    pushProf("Gradient computation (FOAM)")
    tmp<volTensorField> gradGradT
    (
        fvc::grad<vector>(gradT())
    );
    popProf
    timeElapsed = timer_.toc();
    InfoIfVerbose << nl << "Time elapsed: " << timeElapsed << " [s]." << nl << nl;

    // zeptoFOAM gradient of gradient (tensor)
    InfoIfVerbose << "Computing gradient of gradient on device..." << nl;
    timer_.tic();
    pushProf("Gradient Computation (CUDA)")
    tmp<deviceVolTensorField> devGradGradT
    (
        devicefvc::grad<vector>(devGradT())
    );
    popProf
    timeElapsed = timer_.toc();
    InfoIfVerbose << nl << "Time elapsed: " << timeElapsed << " [s]." << nl << nl;

    // Error estimate (gradient of gradient)
    InfoIfVerbose << "Checking error on gradGrad(T): " << nl << nl;
    compareDeviceVolumeFields<tensor>(gradGradT, devGradGradT, verbose);
    InfoIfVerbose << nl;

    // --------------------------------------------------------
    // test mag function on internal fields

    // Compute mag of internal field
    tmp<Field<scalar>> magT = mag(T.primitiveField());
    tmp<deviceField<scalar>> devMagT = mag(devT.internalField());

    // Error estimate (mag(T))
    InfoIfVerbose << "Checking error on mag(T): " << nl << nl;
    compareDeviceFields<scalar>
    (
        magT().cdata(),
        devMagT(),
        devMagT().size(),
        "magT test",
        verbose
    );
    InfoIfVerbose << nl;

    // Compute mag of gradient internal field
    tmp<Field<scalar>> magGradT = mag(gradT.cref().primitiveField());
    tmp<deviceField<scalar>> devMagGradT = mag(devGradT.cref().internalField());

    // Error estimate (magGrad(T))
    InfoIfVerbose << "Checking error on magGrad(T): " << nl << nl;
    compareDeviceFields<scalar>
    (
        magGradT.cref().cdata(),
        devMagGradT.cref(),
        devMagGradT.cref().size(),
        "magGradT test",
        verbose
    );
    InfoIfVerbose << nl;

    // Compute mag of gradient of gradient internal field
    auto magGradGradT = mag(gradGradT().primitiveField());
    auto devMagGradGradT = mag(devGradGradT().internalField());

    // Error estimate (magGradGrad(T))
    InfoIfVerbose << "Checking error on magGrad(T): " << nl << nl;
    compareDeviceFields
    (
        magGradGradT().cdata(),
        devMagGradGradT(),
        devMagGradGradT().size(),
        "magGradGradT test",
        verbose
    );
    InfoIfVerbose << nl;

    Info << "device Pool Max Occupancy: "; printf("%llu", devPool->maxOccupancy());
    Info << " / "; printf("%llu", devPool->size()); Info << " [bytes]" << nl << nl;

    InfoIfVerbose << "End\n" << endl;

    return 0;
}

// ************************************************************************* //

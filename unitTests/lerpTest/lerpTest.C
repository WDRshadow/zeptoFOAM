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
    lerpTest

Group
    unitTests

Description
    Unit test to verify lerpTest and divergence implementation in zeptoFOAM and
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
#include "IFstream.H"
#include "dictionary.H"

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
// #define InfoIfVerbose Info

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

int main(int argc, char *argv[])
{
    bool verbose = true; // checkVerbosity(argc, argv);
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
    uint64 bytesRequired = 131072 + 1024 * uint64(mesh.nCells()) + 8192 * 88;

    InfoIfVerbose << "Creating device memory pool" << nl << nl;
    zeptoFoamInit zeptoFoamCore(bytesRequired);
    fixedSizeMemoryPool* devPool = zeptoFoamCore.device_pool();

    InfoIfVerbose << "Copying mesh..." << nl << nl;
    deviceMesh devMesh(mesh);

    InfoIfVerbose << "Copying Temperature field..." << nl << nl;
    deviceVolumeField<scalar> devT("T", devMesh, T);

    InfoIfVerbose << "Copying Diffusivity field..." << nl << nl;
    deviceVolumeField<scalar> devDT("DT", devMesh, diffusivity);

    InfoIfVerbose<< "\nStarting time loop\n" << endl;

    word fileName = "prova";

    IFstream provaFile(fileName);
    IFstream provaFileFoam(fileName);

    dictionary prova(provaFile);
    dictionary provaFoam(provaFileFoam);


    const auto* NRef = prova.findEntry(word("N"), keyType::REGEX);
    const auto* alphaRef = prova.findEntry(word("alpha"), keyType::REGEX);
    const auto* v1Ref = prova.findEntry(word("v1"), keyType::REGEX);
    const auto* v2Ref = prova.findEntry(word("v2"), keyType::REGEX);
    const auto* v3Ref = prova.findEntry(word("v3"), keyType::REGEX);

    const auto* alphaFoamRef = provaFoam.findEntry(word("alpha"), keyType::REGEX);
    const auto* v1FoamRef = provaFoam.findEntry(word("v1"), keyType::REGEX);
    const auto* v2FoamRef = provaFoam.findEntry(word("v2"), keyType::REGEX);
    const auto* v3FoamRef = provaFoam.findEntry(word("v3"), keyType::REGEX);

    ITstream& is = NRef->stream();
    label N = pTraits<label>(is);

    Info << "N = " << N << endl;

    deviceField<scalar> alpha(N);
    deviceField<vector> v1(N);
    deviceField<vector> v2(N);
    deviceField<vector> v3(N);

    Field<scalar> alphaFoam(N);
    Field<vector> v1Foam(N);
    Field<vector> v2Foam(N);
    Field<vector> v3Foam(N);

    alpha.assign(*alphaRef, -1);
    v1.assign(*v1Ref, -1);
    v2.assign(*v2Ref, -1);
    v3.assign(*v3Ref, -1);

    alphaFoam.assign(*alphaFoamRef, -1);
    v1Foam.assign(*v1FoamRef, -1);
    v2Foam.assign(*v2FoamRef, -1);
    v3Foam.assign(*v3FoamRef, -1);

    Info << "~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~";
    compareDeviceFields<scalar>(alphaFoam.cdata(),alpha,N,"For alpha: ",true);
    Info << "~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~";
    compareDeviceFields<vector>(v1Foam.cdata(),v1,N,"For v1: ",true);
    Info << "~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~";
    compareDeviceFields<vector>(v2Foam.cdata(),v2,N,"For v2: ",true);
    Info << "~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~";
    compareDeviceFields<vector>(v3Foam.cdata(),v3,N,"For v3: ",true);
    Info << "~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~" << nl;

    tmp<deviceField<scalar>> v1xLerp = lerp(v3.component(0)(), v2.component(0)(), alpha);
    tmp<deviceField<scalar>> v1yLerp = lerp(v3.component(1)(), v2.component(1)(), alpha);
    tmp<deviceField<scalar>> v1zLerp = lerp(v3.component(2)(), v2.component(2)(), alpha);
    tmp<deviceField<vector>> v1lerp(new deviceField<vector>(N));
    deviceField<vector>& v1lerpRef = v1lerp.ref();
    v1lerpRef.replace(0, v1xLerp());
    v1lerpRef.replace(1, v1yLerp());
    v1lerpRef.replace(2, v1zLerp());

    //tmp<deviceField<vector>> v1lerp = lerp(v3, v2, alpha);
    tmp<Field<vector>> v1Foamlerp = lerp(v3Foam, v2Foam, alphaFoam);

    Info << "~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~";
    compareDeviceFields<vector>(v1Foamlerp().cdata(),v1lerp(),N,"For lerp (Open vs. zepto): ",true);
    Info << "~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~";
    compareDeviceFields<vector>(v1Foamlerp().cdata(),v1,N,"For lerp (Open vs. initial): ",true);
    Info << "~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~";
    compareDeviceFields<vector>(v1Foam.cdata(),v1lerp(),N,"For lerp (zepto vs. initial): ",true);
    Info << "~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~" << nl << nl;

    tmp<deviceField<vector>> lerpyDerpNeg = neg(v2);
    const deviceField<vector>& lerpyDerpNegRef = lerpyDerpNeg();
    const vector* lerpyDerpNegPtr = lerpyDerpNegRef.cdata();
    for (label ii = 0; ii < N; ++ii)
    {
        Info << lerpyDerpNegPtr[ii] << endl;
    }

    /* for (label ii = 0; ii < N; ++ii)
    {
        Info << "(1.0 - " << alphaFoam.cdata()[ii] << ")*" << v2Foam.cdata()[ii] << " + " << alphaFoam.cdata()[ii] << "*" << v3Foam.cdata()[ii] << " = " << v1Foamlerp().cdata()[ii] << endl;
    }
    Info << nl;
    for (label ii = 0; ii < N; ++ii)
    {
        Info << "(1.0 - " << alpha.cdata()[ii] << ")*" << v2.cdata()[ii] << " + " << alpha.cdata()[ii] << "*" << v3.cdata()[ii] << " = " << v1lerp().cdata()[ii] << endl;
    } */

    // ------------------------------------------------
    // Compare T Field before solution
    /* InfoIfVerbose << "T Field before solution" << nl << nl;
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
        deviceFvMatrix<scalar> devTEqn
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
        // Solve linear system
        auto sp = TEqn.solve();
        auto devSp = devTEqn.solve();

        // ------------------------------------------------
        // Compare Residuals
        scalar initialResidualError = std::abs(sp.initialResidual()-devSp.initialResidual());
        printfIfVerbose("FOAM initial residual   : %23.16e\nDevice initial residual : %23.16e\nDifference              : %23.16e\n",
            sp.initialResidual(), devSp.initialResidual(), initialResidualError);
        Info << "\tInitial residual test for iteration " << T.timeIndex() << ": "
             << testPassedWord(initialResidualError, sp.initialResidual(), devSp.initialResidual(), 1.0 / (1<<29)) << nl << nl;
        scalar finalResidualError = std::abs(sp.finalResidual()-devSp.finalResidual());
        printfIfVerbose("FOAM final residual   : %23.16e\nDevice final residual : %23.16e\nDifference            : %23.16e\n",
            sp.finalResidual(), devSp.finalResidual(), finalResidualError);
        Info << "\tFinal residual test for iteration " << T.timeIndex() << ": "
             << testPassedWord(finalResidualError, sp.initialResidual(), devSp.initialResidual(), 1.0 / (1<<29)) << nl << nl;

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
    Info << " / "; printf("%llu", devPool->size()); Info << " [bytes]" << nl << nl; */

    InfoIfVerbose << "End\n" << endl;

    return 0;
}

// ************************************************************************* //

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

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

int main(int argc, char *argv[])
{
    #include "addCheckCaseOptions.H"
    #include "setRootCaseLists.H"
    #include "createTime.H"
    #include "createMesh.H"

    bool runDivTest  = true;

    #include "createFields.H"

    // * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

    // Compute memory pool required size
    uint64 bytesRequired = 1024 * mesh.nCells();

    Info << "Creating timer" << nl << nl;
    timer timer_;
    scalar timeElapsed;

    Info << "Creating device memory pool" << nl;
    zeptoFoamInit zeptoFoamCore(bytesRequired);
    deviceMemoryPool* devPool = zeptoFoamCore.device_pool();

    Info << "Copying mesh..." << nl;
    deviceMesh<deviceField> devMesh(mesh);

    Info << "Copying Temperature field..." << nl << nl;
    deviceVolumeField<deviceField, scalar> devT("T", devMesh, T);

    // --------------------------------------------------------
    // Gradient

    // OpenFOAM
    Info << "Computing gradient (OpenFOAM)" << nl;
    timer_.tic();
    pushProf("Gradient computation (FOAM)")
    tmp<volVectorField> gradT
    (
        fvc::grad<scalar>(T)
    );
    popProf
    timeElapsed = timer_.toc();
    Info << nl << "Time elapsed: " << timeElapsed << " [s]." << nl << nl;

    // zeptoFOAM
    Info << "Computing gradient on device..." << nl;
    timer_.tic();
    pushProf("Gradient Computation (CUDA)")
    tmp<deviceVolumeField<deviceField, vector>> devGradT
    (
        devicefvc::grad<deviceField, scalar>(devT)
    );
    deviceSynchronize();
    popProf
    timeElapsed = timer_.toc();
    Info << nl << "Time elapsed: " << timeElapsed << " [s]." << nl << nl;

    // Error estimate (internal)
    vector* checkVecPtr;
    scalar  gradError = 0;
    scalar  hstL2Norm = 0;
    scalar  devL2Norm = 0;
    Info << "Checking gradient internal field:" << nl;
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
    printf("\t OpenFOAM gradient (L2 Norm): %23.16e\n", hstL2Norm);
    printf("\tzeptoFOAM gradient (L2 Norm): %23.16e\n", devL2Norm);
    printf("\tTotal error        (L2 Norm): %23.16e\n", gradError);
    Info << nl;
    delete [] checkVecPtr;

    // Error estimate (patches)
    for (label patchi = 0; patchi < devGradT().boundaryField().numPatches(); ++patchi)
    {
        if (gradT().boundaryField()[patchi].type() != "empty")
        {
            gradError = 0;
            hstL2Norm = 0;
            devL2Norm = 0;
            Info << "Checking gradient patch " << patchi << ":" << nl;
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
            printf("\t OpenFOAM gradient (L2 Norm): %23.16e\n", hstL2Norm);
            printf("\tzeptoFOAM gradient (L2 Norm): %23.16e\n", devL2Norm);
            printf("\tTotal error        (L2 Norm): %23.16e\n", gradError);
            Info << nl;
            delete [] checkVecPtr;
        }
    }
    Info << nl;


    // --------------------------------------------------------
    // Divergence

    if (runDivTest)
    {

        // OpenFOAM
        Info << "Computing divergence (OpenFOAM)" << nl;
        timer_.tic();
        pushProf("Divergence computation (FOAM)")
        tmp<volScalarField> laplacianT
        (
            fvc::div<vector>(gradT)
        );
        popProf
        timeElapsed = timer_.toc();
        Info << nl << "Time elapsed: " << timeElapsed << " [s]." << nl << nl;

        // zeptoFOAM
        Info << "Computing divergence on device..." << nl;
        timer_.tic();
        pushProf("Divergence computation (CUDA)")
        tmp<deviceVolumeField<deviceField, scalar>> devLaplacianT
        (
            devicefvc::div<deviceField, vector>(devGradT)
        );
        deviceSynchronize();
        popProf
        timeElapsed = timer_.toc();
        Info << nl << "Time elapsed: " << timeElapsed << " [s]." << nl << nl;

        // Error estimate (internal)
        scalar* checkVecPtr;
        scalar  divError  = 0;
        scalar  hstL2Norm = 0;
        scalar  devL2Norm = 0;
        Info << "Checking divergence internal field:" << nl;
        checkVecPtr = new scalar[devMesh.nCells()];
        devLaplacianT().internalField().copyOut(checkVecPtr);
        for (label celli = 0; celli < devMesh.nCells(); ++celli)
        {
            divError  += std::abs(checkVecPtr[celli] - laplacianT()[celli]);
            hstL2Norm += std::abs(laplacianT()[celli]);
            devL2Norm += std::abs(checkVecPtr[celli]);
        }
        printf("\t OpenFOAM divergence (L2 Norm): %23.16e\n", hstL2Norm);
        printf("\tzeptoFOAM divergence (L2 Norm): %23.16e\n", devL2Norm);
        printf("\tTotal error          (L2 Norm): %23.16e\n", divError);
        Info << nl;
        delete [] checkVecPtr;

        // Error estimate (patches)
        for (label patchi = 0; patchi < devLaplacianT().boundaryField().numPatches(); ++patchi)
        {
            if (laplacianT().boundaryField()[patchi].type() != "empty")
            {
                divError  = 0;
                hstL2Norm = 0;
                devL2Norm = 0;
                Info << "Checking divergence patch " << patchi << ":" << nl;
                checkVecPtr = new scalar[devLaplacianT().boundaryField()[patchi].size()];
                devLaplacianT().boundaryField()[patchi].copyOut(checkVecPtr);
                for (label facei = 0; facei < devLaplacianT().boundaryField()[patchi].size(); ++facei)
                {
                    divError  += std::abs(checkVecPtr[facei] - laplacianT().boundaryField()[patchi].cdata()[facei]);
                    hstL2Norm += std::abs(laplacianT().boundaryField()[patchi].cdata()[facei]);
                    devL2Norm += std::abs(checkVecPtr[facei]);
                }
                printf("\t OpenFOAM divergence (L2 Norm): %23.16e\n", hstL2Norm);
                printf("\tzeptoFOAM divergence (L2 Norm): %23.16e\n", devL2Norm);
                printf("\tTotal error          (L2 Norm): %23.16e\n", divError);
                Info << nl;
                delete [] checkVecPtr;
            }
	    }
        Info << nl;
    }


    Info << "device Pool Max Occupancy: " << static_cast<label>(devPool->maxOccupancy())
          << " / " << static_cast<label>(devPool->size()) << " [bytes]" << nl << nl;
    Info << "End\n" << endl;

    return 0;
}

// ************************************************************************* //

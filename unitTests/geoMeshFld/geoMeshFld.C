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
    geoMeshFld

Group
    unitTests

Description
    Unit test for testing initialization of device mesh geometric quantities
    as device geometric fields.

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

    // --------------------------------------------------------
    // Cell volumes
    InfoIfVerbose << nl << nl << "Copying cell volumes..." << endl;
    const deviceField<scalar>& V_New = devMesh.V__geom();

    // Error estimate (internal)
    scalar fldError = 0;
    scalar hstL2Norm = 0;
    scalar devL2Norm = 0;
    InfoIfVerbose << nl << nl << "\tChecking cell volumes internal field..." << endl;
    scalar* checkSclPtr = new scalar[devMesh.nCells()];
    V_New.copyOut(checkSclPtr);
    for (label celli = 0; celli < devMesh.nCells(); ++celli)
    {
        fldError  += std::abs(checkSclPtr[celli] - mesh.V()[celli]);
        hstL2Norm += std::abs(mesh.V()[celli]);
        devL2Norm += std::abs(checkSclPtr[celli]);
    }
    printfIfVerbose("\t\t OpenFOAM field (L1 Norm): %23.16e\n", hstL2Norm);
    printfIfVerbose("\t\tzeptoFOAM field (L1 Norm): %23.16e\n", devL2Norm);
    printfIfVerbose("\t\tTotal error     (L1 Norm): %23.16e\n", fldError);
    Info << "\tCell volumes test: " << testPassedWord(fldError, hstL2Norm, devL2Norm) << nl << nl;
    InfoIfVerbose << nl;
    delete [] checkSclPtr;

    // --------------------------------------------------------
    // Cell centres
    InfoIfVerbose << "Copying cell centres..." << endl;
    const deviceVolumeField<deviceField, vector>& C_New = devMesh.C__geom();

    // Error estimate (internal)
    fldError = 0;
    hstL2Norm = 0;
    devL2Norm = 0;
    InfoIfVerbose << "\tChecking cell centres internal field..." << endl;
    vector* checkVecPtr = new vector[devMesh.nCells()];
    C_New.internalField().copyOut(checkVecPtr);
    for (label celli = 0; celli < devMesh.nCells(); ++celli)
    {
        scalar tmpVal1 = 0;
        scalar tmpVal2 = 0;
        scalar tmpVal3 = 0;
        for (label cmpt = 0; cmpt < 3; ++cmpt)
        {
            tmpVal1  += std::pow(checkVecPtr[celli][cmpt] - mesh.C()[celli][cmpt], 2);
            tmpVal2 += std::pow(mesh.C()[celli][cmpt], 2);
            tmpVal3 += std::pow(checkVecPtr[celli][cmpt], 2);
        }
        fldError  += std::sqrt(tmpVal1);
        hstL2Norm += std::sqrt(tmpVal2);
        devL2Norm += std::sqrt(tmpVal3);
    }
    printfIfVerbose("\t\t OpenFOAM field (L1 Norm): %23.16e\n", hstL2Norm);
    printfIfVerbose("\t\tzeptoFOAM field (L1 Norm): %23.16e\n", devL2Norm);
    printfIfVerbose("\t\tTotal error     (L1 Norm): %23.16e\n", fldError);
    Info << "\tCell centres internal field test: " << testPassedWord(fldError, hstL2Norm, devL2Norm) << nl << nl;
    delete [] checkVecPtr;

    // Error estimate (patches)
    for (label patchi = 0; patchi < mesh.C().boundaryField().size(); ++patchi)
    {
        scalar fldError = 0;
        hstL2Norm = 0;
        devL2Norm = 0;
        InfoIfVerbose << "\tChecking cell centres patch " << patchi << ":" << nl;
        checkVecPtr = new vector[mesh.C().boundaryField()[patchi].size()];
        C_New.boundaryField()[patchi].copyOut(checkVecPtr);
        for (label facei = 0; facei < mesh.C().boundaryField()[patchi].size(); ++facei)
        {
            scalar tmpVal1 = 0;
            scalar tmpVal2 = 0;
            scalar tmpVal3 = 0;
            for (label cmpt = 0; cmpt < 3; ++cmpt)
            {
                tmpVal1  += std::pow(checkVecPtr[facei][cmpt] - mesh.C().boundaryField()[patchi].cdata()[facei][cmpt], 2);
                tmpVal2 += std::pow(mesh.C().boundaryField()[patchi].cdata()[facei][cmpt], 2);
                tmpVal3 += std::pow(checkVecPtr[facei][cmpt], 2);
            }
            fldError  += std::sqrt(tmpVal1);
            hstL2Norm += std::sqrt(tmpVal2);
            devL2Norm += std::sqrt(tmpVal3);
        }
        printfIfVerbose("\t\t OpenFOAM field (L1 Norm): %23.16e\n", hstL2Norm);
        printfIfVerbose("\t\tzeptoFOAM field (L1 Norm): %23.16e\n", devL2Norm);
        printfIfVerbose("\t\tTotal error     (L1 Norm): %23.16e\n", fldError);
        Info << "\tCell centres patch " << patchi << " test: " << testPassedWord(fldError, hstL2Norm, devL2Norm) << nl << nl;
        delete [] checkVecPtr;
    }
    InfoIfVerbose << nl << nl;

    // --------------------------------------------------------
    // Face centres
    InfoIfVerbose << "Copying face centres..." << endl;
    const deviceSurfaceField<deviceField, vector>& Cf_New = devMesh.Cf__geom();

    // Error estimate (internal)
    fldError = 0;
    hstL2Norm = 0;
    devL2Norm = 0;
    InfoIfVerbose << "\tChecking face centres internal field..." << endl;
    checkVecPtr = new vector[devMesh.nInternalFaces()];
    Cf_New.internalField().copyOut(checkVecPtr);
    for (label facei = 0; facei < devMesh.nInternalFaces(); ++facei)
    {
        scalar tmpVal1 = 0;
        scalar tmpVal2 = 0;
        scalar tmpVal3 = 0;
        for (label cmpt = 0; cmpt < 3; ++cmpt)
        {
            tmpVal1 += std::pow(checkVecPtr[facei][cmpt] - mesh.Cf()[facei][cmpt], 2);
            tmpVal2 += std::pow(mesh.Cf()[facei][cmpt], 2);
            tmpVal3 += std::pow(checkVecPtr[facei][cmpt], 2);
        }
        fldError  += std::sqrt(tmpVal1);
        hstL2Norm += std::sqrt(tmpVal2);
        devL2Norm += std::sqrt(tmpVal3);
    }
    printfIfVerbose("\t\t OpenFOAM field (L1 Norm): %23.16e\n", hstL2Norm);
    printfIfVerbose("\t\tzeptoFOAM field (L1 Norm): %23.16e\n", devL2Norm);
    printfIfVerbose("\t\tTotal error     (L1 Norm): %23.16e\n", fldError);
    Info << "\tFace centres internal field test: " << testPassedWord(fldError, hstL2Norm, devL2Norm) << nl << nl;
    delete [] checkVecPtr;

    // Error estimate (patches)
    for (label patchi = 0; patchi < mesh.Cf().boundaryField().size(); ++patchi)
    {
        scalar fldError = 0;
        hstL2Norm = 0;
        devL2Norm = 0;
        InfoIfVerbose << "\tChecking face centres patch " << patchi << ":" << nl;
        checkVecPtr = new vector[mesh.Cf().boundaryField()[patchi].size()];
        Cf_New.boundaryField()[patchi].copyOut(checkVecPtr);
        for (label facei = 0; facei < mesh.Cf().boundaryField()[patchi].size(); ++facei)
        {
            scalar tmpVal1 = 0;
            scalar tmpVal2 = 0;
            scalar tmpVal3 = 0;
            for (label cmpt = 0; cmpt < 3; ++cmpt)
            {
                tmpVal1  += std::pow(checkVecPtr[facei][cmpt] - mesh.Cf().boundaryField()[patchi].cdata()[facei][cmpt], 2);
                tmpVal2 += std::pow(mesh.Cf().boundaryField()[patchi].cdata()[facei][cmpt], 2);
                tmpVal3 += std::pow(checkVecPtr[facei][cmpt], 2);
            }
            fldError  += std::sqrt(tmpVal1);
            hstL2Norm += std::sqrt(tmpVal2);
            devL2Norm += std::sqrt(tmpVal3);
        }
        printfIfVerbose("\t\t OpenFOAM field (L1 Norm): %23.16e\n", hstL2Norm);
        printfIfVerbose("\t\tzeptoFOAM field (L1 Norm): %23.16e\n", devL2Norm);
        printfIfVerbose("\t\tTotal error     (L1 Norm): %23.16e\n", fldError);
        Info << "\tFace centres patch " << patchi << " test: " << testPassedWord(fldError, hstL2Norm, devL2Norm) << nl << nl;
        delete [] checkVecPtr;
    }
    InfoIfVerbose << nl << nl;

    // --------------------------------------------------------
    // Face area vectors
    InfoIfVerbose << "Copying face area vectors..." << endl;
    const deviceSurfaceField<deviceField, vector>& Sf_New = devMesh.Sf__geom();

    // Error estimate (internal)
    fldError = 0;
    hstL2Norm = 0;
    devL2Norm = 0;
    InfoIfVerbose << "\tChecking face area vectors internal field..." << endl;
    checkVecPtr = new vector[devMesh.nInternalFaces()];
    Sf_New.internalField().copyOut(checkVecPtr);
    for (label facei = 0; facei < devMesh.nInternalFaces(); ++facei)
    {
        scalar tmpVal1 = 0;
        scalar tmpVal2 = 0;
        scalar tmpVal3 = 0;
        for (label cmpt = 0; cmpt < 3; ++cmpt)
        {
            tmpVal1 += std::pow(checkVecPtr[facei][cmpt] - mesh.Sf()[facei][cmpt], 2);
            tmpVal2 += std::pow(mesh.Sf()[facei][cmpt], 2);
            tmpVal3 += std::pow(checkVecPtr[facei][cmpt], 2);
        }
        fldError  += std::sqrt(tmpVal1);
        hstL2Norm += std::sqrt(tmpVal2);
        devL2Norm += std::sqrt(tmpVal3);
    }
    printfIfVerbose("\t\t OpenFOAM field (L1 Norm): %23.16e\n", hstL2Norm);
    printfIfVerbose("\t\tzeptoFOAM field (L1 Norm): %23.16e\n", devL2Norm);
    printfIfVerbose("\t\tTotal error     (L1 Norm): %23.16e\n", fldError);
    Info << "\tFace area vectors internal field test: " << testPassedWord(fldError, hstL2Norm, devL2Norm) << nl << nl;
    delete [] checkVecPtr;

    // Error estimate (patches)
    for (label patchi = 0; patchi < mesh.Sf().boundaryField().size(); ++patchi)
    {
        scalar fldError = 0;
        hstL2Norm = 0;
        devL2Norm = 0;
        InfoIfVerbose << "\tChecking face area vectors patch " << patchi << ":" << nl;
        checkVecPtr = new vector[mesh.Sf().boundaryField()[patchi].size()];
        Sf_New.boundaryField()[patchi].copyOut(checkVecPtr);
        for (label facei = 0; facei < mesh.Sf().boundaryField()[patchi].size(); ++facei)
        {
            scalar tmpVal1 = 0;
            scalar tmpVal2 = 0;
            scalar tmpVal3 = 0;
            for (label cmpt = 0; cmpt < 3; ++cmpt)
            {
                tmpVal1 += std::pow(checkVecPtr[facei][cmpt] - mesh.Sf().boundaryField()[patchi].cdata()[facei][cmpt], 2);
                tmpVal2 += std::pow(mesh.Sf().boundaryField()[patchi].cdata()[facei][cmpt], 2);
                tmpVal3 += std::pow(checkVecPtr[facei][cmpt], 2);
            }
            fldError  += std::sqrt(tmpVal1);
            hstL2Norm += std::sqrt(tmpVal2);
            devL2Norm += std::sqrt(tmpVal3);
        }
        printfIfVerbose("\t\t OpenFOAM field (L1 Norm): %23.16e\n", hstL2Norm);
        printfIfVerbose("\t\tzeptoFOAM field (L1 Norm): %23.16e\n", devL2Norm);
        printfIfVerbose("\t\tTotal error     (L1 Norm): %23.16e\n", fldError);
        Info << "\tFace area vectors patch " << patchi << " test: " << testPassedWord(fldError, hstL2Norm, devL2Norm) << nl << nl;
        delete [] checkVecPtr;
    }
    InfoIfVerbose << nl << nl;

    // --------------------------------------------------------
    // Face areas
    InfoIfVerbose << "Copying face areas..." << endl;
    const deviceSurfaceField<deviceField, scalar>& magSf_New = devMesh.magSf__geom();

    // Error estimate (internal)
    fldError = 0;
    hstL2Norm = 0;
    devL2Norm = 0;
    InfoIfVerbose << "\tChecking face areas internal field..." << endl;
    checkSclPtr = new scalar[devMesh.nInternalFaces()];
    magSf_New.internalField().copyOut(checkSclPtr);;
    for (label facei = 0; facei < devMesh.nInternalFaces(); ++facei)
    {
        fldError  += std::abs(checkSclPtr[facei] - mesh.magSf()[facei]);
        hstL2Norm += std::abs(mesh.magSf()[facei]);
        devL2Norm += std::abs(checkSclPtr[facei]);
    }
    printfIfVerbose("\t\t OpenFOAM field (L1 Norm): %23.16e\n", hstL2Norm);
    printfIfVerbose("\t\tzeptoFOAM field (L1 Norm): %23.16e\n", devL2Norm);
    printfIfVerbose("\t\tTotal error     (L1 Norm): %23.16e\n", fldError);
    Info << "\tFace areas internal field test: " << testPassedWord(fldError, hstL2Norm, devL2Norm) << nl << nl;
    delete [] checkSclPtr;

    // Error estimate (patches)
    for (label patchi = 0; patchi < mesh.magSf().boundaryField().size(); ++patchi)
    {
        scalar fldError = 0;
        hstL2Norm = 0;
        devL2Norm = 0;
        InfoIfVerbose << "\tChecking face areas patch " << patchi << ":" << nl;
        checkSclPtr = new scalar[mesh.magSf().boundaryField()[patchi].size()];
        magSf_New.boundaryField()[patchi].copyOut(checkSclPtr);
        for (label facei = 0; facei < mesh.magSf().boundaryField()[patchi].size(); ++facei)
        {
            fldError  += std::abs(checkSclPtr[facei] - mesh.magSf().boundaryField()[patchi].cdata()[facei]);
            hstL2Norm += std::abs(mesh.magSf().boundaryField()[patchi].cdata()[facei]);
            devL2Norm += std::abs(checkSclPtr[facei]);
        }
        printfIfVerbose("\t\t OpenFOAM field (L1 Norm): %23.16e\n", hstL2Norm);
        printfIfVerbose("\t\tzeptoFOAM field (L1 Norm): %23.16e\n", devL2Norm);
        printfIfVerbose("\t\tTotal error     (L1 Norm): %23.16e\n", fldError);
        Info << "\tFace areas patch " << patchi << " test: " << testPassedWord(fldError, hstL2Norm, devL2Norm) << nl << nl;
        delete [] checkSclPtr;
    }
    InfoIfVerbose << nl << nl;

    InfoIfVerbose << "Done!" << endl;

    InfoIfVerbose << "device Pool Max Occupancy: " << static_cast<label>(devPool->maxOccupancy())
          << " / " << static_cast<label>(devPool->size()) << " [bytes]" << nl << nl;
    InfoIfVerbose << "End\n" << endl;

    return 0;
}

// ************************************************************************* //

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
    fixedSizeMemoryPool* devPool = zeptoFoamCore.device_pool();

    InfoIfVerbose << "Copying mesh..." << nl;
    deviceMesh<deviceField> devMesh(mesh);

    scalar* checkSclPtr = nullptr;
    vector* checkVecPtr = nullptr;
    scalar fldError = 0;
    scalar hstL2Norm = 0;
    scalar devL2Norm = 0;

    // --------------------------------------------------------
    // Cell volumes
    InfoIfVerbose << nl << nl << "Copying cell volumes..." << endl;
    const deviceField<scalar>& V_New = devMesh.V();
    compareDeviceFields<deviceField, scalar>
    (
        mesh.V().cdata(),
        V_New,
        devMesh.nCells(),
        "cell volumes internal field",
        verbose,
        "V zeptoFOAM",
        "V  OpenFOAM"
    );

    // --------------------------------------------------------
    // Cell centres
    InfoIfVerbose << "Copying cell centres..." << nl << nl;
    compareDeviceVolumeFields<deviceField, vector>(mesh.C(), devMesh.C(), verbose);
    InfoIfVerbose << nl;

    // --------------------------------------------------------
    // Face centres
    InfoIfVerbose << "Copying face centres..." << nl << nl;
    compareDeviceSurfaceFields<deviceField, vector>(mesh.Cf(), devMesh.Cf(), verbose);
    InfoIfVerbose << nl;

    // --------------------------------------------------------
    // Face area vectors
    InfoIfVerbose << "Copying face area vectors..." << nl << nl;
    compareDeviceSurfaceFields<deviceField, vector>(mesh.Sf(), devMesh.Sf(), verbose);
    InfoIfVerbose << nl;

    // --------------------------------------------------------
    // Face areas
    InfoIfVerbose << "Copying face areas..." << nl << nl;
    compareDeviceSurfaceFields<deviceField, scalar>(mesh.magSf(), devMesh.magSf(), verbose);
    InfoIfVerbose << nl;

    // --------------------------------------------------------

    InfoIfVerbose << "Done!" << nl << nl;

    InfoIfVerbose << "device Pool Max Occupancy: " << static_cast<label>(devPool->maxOccupancy())
          << " / " << static_cast<label>(devPool->size()) << " [bytes]" << nl << nl;
    InfoIfVerbose << "End\n" << nl;

    return 0;
}

// ************************************************************************* //

/*---------------------------------------------------------------------------*\
-------------------------------------------------------------------------------
    Copyright (C) 2023-2024 CINECA
    Copyright (C) 2011-2016 OpenFOAM Foundation
    Copyright (C) 2019 OpenCFD Ltd.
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
    deviceSimpleFoam

Group
    grpIncompressibleSolvers

Description
    Steady-state solver for incompressible, turbulent flows.

    \heading Solver details
    The solver uses the SIMPLE algorithm to solve the continuity equation:

        \f[
            \div \vec{U} = 0
        \f]

    and momentum equation:

        \f[
            \div \left( \vec{U} \vec{U} \right) - \div \gvec{R}
          = - \grad p + \vec{S}_U
        \f]

    Where:
    \vartable
        \vec{U} | Velocity
        p       | Pressure
        \vec{R} | Stress tensor
        \vec{S}_U | Momentum source
    \endvartable

    \heading Required fields
    \plaintable
        U       | Velocity [m/s]
        p       | Kinematic pressure, p/rho [m2/s2]
        \<turbulence fields\> | As required by user selection
    \endplaintable

\*---------------------------------------------------------------------------*/

#include "deviceTurbulentTransportModel.H"
#include "fvCFD.H"
#include "deviceSinglePhaseTransportModel.H"
#include "deviceConstrainHbyA.H"
#include "deviceAdjustPhi.H"
#include "deviceConstrainPressure.H"
#include "simpleControl.H"
#include "fvOptions.H"

#include "zeptoFoamInit.H"
#include "deviceMesh.H"
#include "deviceGeometricField.H"
#include "deviceFvMatrix.H"
#include "deviceFvMatricesFwd.H"
#include "devicefvm.H"
#include "devicefvc.H"
#include "deviceTurbulenceModel.H"

#include "singlePhaseTransportModel.H"
#include "turbulentTransportModel.H"

#include "benchmark_utils.hpp"
#include <filesystem>
#include <cuda_profiler_api.h>
#include <nvtx3/nvToolsExt.h>

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

int main(int argc, char *argv[])
{
    argList::addNote
    (
        "Steady-state solver for incompressible, turbulent flows."
    );
    argList::addOption
    (
        "pool",
        "pooltype",
        "choose memory pool"
    );

    argList::addOption
    (
        "poolsize",
        "size [GB]",
        "memory poolsize in GB"
    );

    // #include "postProcess.H"

    #include "addCheckCaseOptions.H"
    #include "setRootCaseLists.H"
    const word pool = args.getOrDefault<word>("pool",word::null);
    const scalar poolSize = args.getOrDefault<scalar>("poolsize",0)*1024ul*1024*1024;
    if (pool == word::null){
        Info<<"did not specify memory pool type"<<endl;
        return 2;
    };

    #include "createTime.H"
    #include "createMesh.H"
    #include "createControl.H"
    #include "createFields.H"

  //  turbulence->validate();

    // * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

    // Compute memory pool required size
    //uint64_t bytesRequired = std::min(131072 + 2048LLU*mesh.nCells()*2, 60129542144ULL);

    Info << "Creating device memory pool" << nl << nl;
    zeptoFoamInit zeptoFoamCore(poolSize,pool);
    MemoryPool* devPool = zeptoFoamCore.device_pool();

    Info << "Copying mesh..." << nl << nl;
    deviceMesh devMesh(mesh);

    Info << "Copying Pressure field..." << nl << nl;
    deviceVolScalarField devp("p", devMesh, p);

    Info << "Copying phi field..." << nl << nl;
    deviceSurfaceScalarField devphi("phi", devMesh, phi);

    Info << "Copying Velocity field..." << nl << nl;
    deviceVolVectorField devU("U", devMesh, U);

    Info << "Creating device turbulence model" << nl << nl;
    deviceSinglePhaseTransportModel devLaminarTransport(devU, devphi);

    const std::string devTurbProp = runTime.constant() + "/deviceturbulenceProperties";
    if(!isFile(devTurbProp))
    {
        std::filesystem::create_symlink("turbulenceProperties", devTurbProp);
    }

    autoPtr<incompressible::deviceturbulenceModel> deviceTurb
    (
        incompressible::deviceturbulenceModel::New(devU, devphi, devLaminarTransport)
    );
    deviceTurb->validate();

    // * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

    Info<< "\nStarting time loop\n" << endl;

    Info<< "create duration vectors" << endl;
    duration_vector Uassembly;
    duration_vector Upred;
    duration_vector Usolve;
    duration_vector Passembly;
    duration_vector Psolve;
    duration_vector turboCorrect;
    duration_vector simpleLoop;
    duration time_elapsed;
    INITBENCH()

    while (simple.loop())
    {
        devp.storePrevIter();

        Info<< "Time = " << runTime.timeName() << nl << endl;

        if ((runTime.timeIndex() > 1) && (Pstream::master()) )
        {
            Info << "Start cuda profiling from " << runTime.timeIndex() << " step" << nl;
            cudaProfilerStart();
        }

        nvtxRangePushA("simple loop");
        auto start_simple = hrc::now();
        // #include "CourantNo.H"

        #include "UEqn.H"
        #include "pEqn.H"

        // laminarTransport.correct();
        nvtxRangePushA("turbulence correct");
        BENCHMARK(time_elapsed,
            deviceTurb->correct();
        )
        nvtxRangePop();
        turboCorrect.push_back(time_elapsed);

        #include "copyUpNutFieldsToDevice.H"
        auto end_simple = hrc::now();
        nvtxRangePop();

        simpleLoop.push_back(end_simple - start_simple);

        runTime.write();

        Info << "device Pool occupancy: " << devPool->occupancy() << nl << nl;

        runTime.printExecutionTime(Info);
    }

    Info
        << "device Pool Max Occupancy: " << devPool->maxOccupancy()
        << " / " << devPool->size() << " [bytes]" << nl;

    Info << "End\n" << endl;
    cudaProfilerStop();

    if(Pstream::master()){
        std::cout<<"Simple loop mean [ms]: "<< mean(simpleLoop,1) <<std::endl;
        std::cout<<"Uassembly mean [ms]: "<< mean(Uassembly,1) <<std::endl;
        std::cout<<"U predictor  mean [ms]: "<< mean(Upred,1) <<std::endl;
        std::cout<<"Usolve  mean [ms]: "<< mean(Usolve,1) <<std::endl;
        std::cout<<"Passembly mean [ms]: "<< mean(Passembly,1) <<std::endl;
        std::cout<<"Psolve mean [ms]: "<< mean(Psolve,1) <<std::endl;
        std::cout<<"Turbo correct mean [ms]: "<< mean(turboCorrect,1) <<std::endl;
    };

    return 0;
}

// ************************************************************************* //

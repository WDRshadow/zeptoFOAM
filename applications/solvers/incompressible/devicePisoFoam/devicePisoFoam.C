/*---------------------------------------------------------------------------*\
-------------------------------------------------------------------------------
    Copyright (C) 2023-2024 CINECA
    Copyright (C) 2011-2017 OpenFOAM Foundation
    Copyright (C) 2023 OpenCFD Ltd.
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
    pisoFoam

Group
    grpIncompressibleSolvers

Description
    Transient solver for incompressible, turbulent flow, using the PISO
    algorithm.

    \heading Solver details
    The solver uses the PISO algorithm to solve the continuity equation:

        \f[
            \div \vec{U} = 0
        \f]

    and momentum equation:

        \f[
            \ddt{\vec{U}} + \div \left( \vec{U} \vec{U} \right) - \div \gvec{R}
          = - \grad p
        \f]

    Where:
    \vartable
        \vec{U} | Velocity
        p       | Pressure
        \vec{R} | Stress tensor
    \endvartable

    Sub-models include:
    - turbulence modelling, i.e. laminar, RAS or LES
    - run-time selectable MRF and finite volume options, e.g. explicit porosity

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
#include "pisoControl.H"
#include "fvOptions.H"
#include "deviceConstrainHbyA.H"
#include "deviceAdjustPhi.H"
#include "deviceConstrainPressure.H"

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

#include <filesystem>

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

int main(int argc, char *argv[])
{
    argList::addNote
    (
        "Transient solver for incompressible, turbulent flow,"
        " using the PISO algorithm."
    );

    // #include "postProcess.H"

    #include "addCheckCaseOptions.H"
    #include "setRootCaseLists.H"
    #include "createTime.H"
    #include "createMesh.H"
    #include "createControl.H"
    #include "createFields.H"
    #include "initContinuityErrs.H"

    // turbulence->validate();

    // * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

    // Compute memory pool required size
    uint64_t bytesRequired = std::min(131072 + 2048LLU*mesh.nCells(), 60129542144ULL);

    Info << "Creating device memory pool" << nl << nl;
    zeptoFoamInit zeptoFoamCore(bytesRequired);
    MemoryPool* devPool = zeptoFoamCore.device_pool();

    Info << "Copying mesh..." << nl << nl;
    deviceMesh devMesh(mesh);

    Info << "Copying Pressure field..." << nl << nl;
    deviceVolScalarField devp("p", devMesh, p);
    //conical diffuser hardcoded value - UGLY
    devp.boundaryField().setUpFixedMean(0.0);

    Info << "Copying phi field..." << nl << nl;
    deviceSurfaceScalarField devphi("phi", devMesh, phi);

    Info << "Copying Velocity field..." << nl << nl;
    deviceVolVectorField devU("U", devMesh, U);
    devU.boundaryField().setUpInletOutlet(devphi, pTraits<vector>::zero);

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

    while (runTime.loop())
    {
        Info<< "Time = " << runTime.timeName() << nl << endl;

        // #include "CourantNo.H"

        #include "UEqn.H"

        // --- PISO loop
        while (piso.correct())
        {
            #include "pEqn.H"
        }

        // laminarTransport.correct();
        deviceTurb->correct();
        
	#include "copyUpNutFieldsToDevice.H"
	
	runTime.write();

        Info << "device Pool occupancy: " << devPool->occupancy() << nl << nl;

        runTime.printExecutionTime(Info);
    }

    Info
        << "device Pool Max Occupancy: " << devPool->maxOccupancy()
        << " / " << devPool->size() << " [bytes]" << nl;;

    Info << "End\n" << endl;

    return 0;
}

// ************************************************************************* //

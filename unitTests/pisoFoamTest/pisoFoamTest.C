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
    icoFoamTest

Group
    grpIncompressibleSolvers

Description
    Transient solver for incompressible, laminar flow of Newtonian fluids.

    \heading Solver details
    The solver uses the PISO algorithm to solve the continuity equation:

        \f[
            \div \vec{U} = 0
        \f]

    and momentum equation:

        \f[
            \ddt{\vec{U}}
          + \div \left( \vec{U} \vec{U} \right)
          - \div \left(\nu \grad \vec{U} \right)
          = - \grad p
        \f]

    Where:
    \vartable
        \vec{U} | Velocity
        p       | Pressure
    \endvartable

    \heading Required fields
    \plaintable
        U       | Velocity [m/s]
        p       | Kinematic pressure, p/rho [m2/s2]
    \endplaintable

\*---------------------------------------------------------------------------*/

#include "fvCFD.H"
#include "singlePhaseTransportModel.H"
#include "turbulentTransportModel.H"
#include "deviceConstrainHbyA.H"
#include "pisoControl.H"
#include "fvOptions.H"

#include "zeptoFoamInit.H"
#include "deviceMesh.H"
#include "deviceVolumeField.H"
#include "deviceSurfaceField.H"
#include "deviceFvMatrix.H"
#include "deviceFvMatricesFwd.H"
#include "devicefvm.H"
#include "devicefvc.H"
#include "devicePisoWrappers.H"
#include "deviceTurbulenceModel.H"

#include "unitTestTools.H"

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

int main(int argc, char *argv[])
{
    bool verbose = checkVerbosity(argc, argv);
    argList::addNote
    (
        "Transient solver for incompressible, laminar flow"
        " of Newtonian fluids."
    );

    // #include "postProcess.H"

    #include "addCheckCaseOptions.H"
    #include "setRootCaseLists.H"
    #include "createTime.H"
    #include "createMesh.H"

    pisoControl piso(mesh);

    #include "createFields.H"

    turbulence->validate();
    // * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

    // Compute memory pool required size
    uint64 bytesRequired = std::min(131072 + 2048LLU*mesh.nCells(), 60129542144ULL);

    InfoIfVerbose << "Creating device memory pool" << nl << nl;
    zeptoFoamInit zeptoFoamCore(bytesRequired);
    fixedSizeMemoryPool* devPool = zeptoFoamCore.device_pool();

    InfoIfVerbose << "Copying mesh..." << nl << nl;
    deviceMesh<deviceField> devMesh(mesh);

    InfoIfVerbose << "Copying Pressure field..." << nl << nl;
    deviceVolumeField<deviceField, scalar> devp("p", devMesh, p);

    InfoIfVerbose << "Copying Velocity field..." << nl << nl;
    deviceVolumeField<deviceField, vector> devU("U", devMesh, U);

    InfoIfVerbose << "Copying phi field..." << nl << nl;
    deviceSurfaceField<deviceField, scalar> devphi("phi", devMesh, phi);

    Info << "Creating device turbulence model" << nl << nl;
    volScalarField nutFoam(turbulence().nut()());
    autoPtr<deviceTurbulenceModel<deviceField>> deviceTurb(deviceTurbulenceModel<deviceField>::New
    (
        "WALE",
		turbulence(),
		devU,
		nutFoam
    ));
    // * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

    // ------------------------------------------------
    // Compare U before execution
    InfoIfVerbose << "U before execution: " << nl << nl;
    compareDeviceVolumeFields<deviceField, vector>(U, devU, verbose, true);
    InfoIfVerbose << nl;

    // ------------------------------------------------
    // Compare p before execution
    InfoIfVerbose << "p before execution: " << nl << nl;
    compareDeviceVolumeFields<deviceField, scalar>(p, devp, verbose, true);
    InfoIfVerbose << nl;

    // ------------------------------------------------
    // Compare p before execution
    InfoIfVerbose << "phi before execution: " << nl << nl;
    compareDeviceSurfaceFields<deviceField, scalar>(phi, devphi, verbose, true);
    InfoIfVerbose << nl;

    InfoIfVerbose<< "\nStarting time loop\n" << endl;

    while (runTime.loop())
    {
        InfoIfVerbose<< "Time = " << runTime.timeName() << nl << endl;

        #include "CourantNo.H"

        // ------------------------------------------------
        // Velocity equaiton matrix
        fvVectorMatrix UEqn
        (
            fvm::ddt(U)
          + fvm::div(phi, U)
          + turbulence->divDevReff(U)
        );

        deviceFvMatrix<deviceField, vector> devUEqn
        (
             devicefvm::ddt<deviceField, vector>(devU)
           + devicefvm::div<deviceField, vector>(devphi, devU)
           + deviceTurb->divDevReff(devU)
        );

        // ------------------------------------------------
        // Compare U equation linear systems
        InfoIfVerbose << "U equation linear system matrices at iteration " << U.timeIndex() << ":" << nl << nl;
        compareFvMatrices<deviceField, vector>(UEqn, devUEqn, verbose);
        InfoIfVerbose << nl;

        // ------------------------------------------------
        // Solve U equation linear systems
        auto sp = solve(UEqn == -fvc::grad(p));
        auto devSp = solve(devUEqn == -devicefvc::grad(devp));

        // ------------------------------------------------
        // Compare Residuals for U linear system
        for (label cmpt = 0; cmpt < 3; ++cmpt)
        {
            scalar initialResidualError = std::abs(sp.initialResidual()[cmpt]-devSp.initialResidual()[cmpt]);
            InfoIfVerbose << "For component " <<  cmpt << ": " << endl;
            printfIfVerbose("FOAM initial residual   : %23.16e\nDevice initial residual : %23.16e\nDifference              : %23.16e\n",
                sp.initialResidual()[cmpt], devSp.initialResidual()[cmpt], initialResidualError);
            Info << "\tInitial residual test for iteration " << U.timeIndex() << " of component " << cmpt << ": "
                << testPassedWord(initialResidualError, sp.initialResidual()[cmpt], devSp.initialResidual()[cmpt], 1.0 / (1<<29)) << nl << nl;
            scalar finalResidualError = std::abs(sp.finalResidual()[cmpt]-devSp.finalResidual()[cmpt]);
            Info << "For component " <<  cmpt << ": " << endl;
            printfIfVerbose("FOAM final residual   : %23.16e\nDevice final residual : %23.16e\nDifference            : %23.16e\n",
                sp.finalResidual()[cmpt], devSp.finalResidual()[cmpt], finalResidualError);
            Info << "\tFinal residual test for iteration " << U.timeIndex() << ": "
                << testPassedWord(finalResidualError, sp.initialResidual()[cmpt], devSp.initialResidual()[cmpt], 1.0 / (1<<29)) << nl << nl;
        }

        // ------------------------------------------------
        // Compare U after linear system solution
        InfoIfVerbose << "U after linear system solution at iteration " << U.timeIndex() << ":" << nl << nl;
        compareDeviceVolumeFields<deviceField, vector>(U, devU, verbose, true);
        InfoIfVerbose << nl;

        // --- PISO loop
        while (piso.correct())
        {

            // ------------------------------------------------
            // Compute rAU
            volScalarField rAU(1.0/UEqn.A());
            deviceVolumeField<deviceField, scalar> devrAU(devUEqn.A().ref().reciprocal());

            // ------------------------------------------------
            // Compare rAU
            InfoIfVerbose << "rAU at iteration " << U.timeIndex() << ":" << nl << nl;
            compareDeviceVolumeFields<deviceField, scalar>(rAU, devrAU, verbose);
            InfoIfVerbose << nl;

            // ------------------------------------------------
            // Compute HbyA
            volVectorField HbyA(constrainHbyA(rAU*UEqn.H(), U, p));
            deviceVolumeField<deviceField, vector> devHbyA(constrainHbyA(devrAU*devUEqn.H(), devU, devp));

            // ------------------------------------------------
            // Compare HbyA
            InfoIfVerbose << "HbyA at iteration " << U.timeIndex() << ":" << nl << nl;
            compareDeviceVolumeFields<deviceField, vector>(HbyA, devHbyA, verbose);
            InfoIfVerbose << nl;

            // ------------------------------------------------
            // Compute phiHbyA
            surfaceScalarField phiHbyA
            (
                "phiHbyA",
                fvc::flux(HbyA)
              // + fvc::interpolate(rAU)*fvc::ddtCorr(U, phi)
            );
            deviceSurfaceField<deviceField, scalar> devPhiHbyA
            (
                "devPhiHbyA",
                devicefvc::flux(devHbyA)
              // + devicefvc::interpolate(rAU)*devicefvc::ddtCorr(U, phi)
            );

            // ------------------------------------------------
            // Compare phiHbyA
            InfoIfVerbose << "phiHbyA at iteration " << U.timeIndex() << ":" << nl << nl;
            compareDeviceSurfaceFields<deviceField, scalar>(phiHbyA, devPhiHbyA, verbose);
            InfoIfVerbose << nl;

            // ------------------------------------------------
            // adjust Phi
            adjustPhi(phiHbyA, U, p);
            deviceAdjustPhi(devPhiHbyA, devU, devp);

            // ------------------------------------------------
            // Compare phiHbyA after adjustPhi
            InfoIfVerbose << "phiHbyA after adjustPhi at iteration " << U.timeIndex() << ":" << nl << nl;
            compareDeviceSurfaceFields<deviceField, scalar>(phiHbyA, devPhiHbyA, verbose);
            InfoIfVerbose << nl;

            // ------------------------------------------------
            // Compare p after adjustPhi
            InfoIfVerbose << "p after adjustPhi at iteration " << U.timeIndex() << ":" << nl << nl;
            compareDeviceVolumeFields<deviceField, scalar>(p, devp, verbose, true);
            InfoIfVerbose << nl;

            // ------------------------------------------------
            // Update the pressure BCs to ensure flux consistency
            constrainPressure(p, U, phiHbyA, rAU);
            deviceConstrainPressure(devp, devU, devPhiHbyA, devrAU);

            // ------------------------------------------------
            // Compare p after constrainPressure
            InfoIfVerbose << "p after constrainPressure at iteration " << U.timeIndex() << ":" << nl << nl;
            compareDeviceVolumeFields<deviceField, scalar>(p, devp, verbose, true);
            InfoIfVerbose << nl;

            // Non-orthogonal pressure corrector loop
            while (piso.correctNonOrthogonal())
            {

                // ------------------------------------------------
                // Pressure corrector matrix
                fvScalarMatrix pEqn
                (
                    fvm::laplacian(rAU, p) == fvc::div(phiHbyA)
                );
                deviceFvMatrix<deviceField, scalar> devpEqn
                (
                    devicefvm::laplacian<deviceField, scalar, scalar>(devrAU, devp) == devicefvc::div(devPhiHbyA)
                );

                // ------------------------------------------------
                // Compare pressure equation linear system
                InfoIfVerbose << "Pressure equation linear system matrices at iteration " << U.timeIndex() << ":" << nl << nl;
                compareFvMatrices<deviceField, scalar>(pEqn, devpEqn, verbose);
                InfoIfVerbose << nl;

                // ------------------------------------------------
                // Set pressure reference
                pEqn.setReference(pRefCell, pRefValue);
                devpEqn.setReference(pRefCell, pRefValue);

                // ------------------------------------------------
                // Compare pressure equation linear system after setReference
                InfoIfVerbose << "Pressure equation linear system matrices after setReference at iteration " << U.timeIndex() << ":" << nl << nl;
                compareFvMatrices<deviceField, scalar>(pEqn, devpEqn, verbose);
                InfoIfVerbose << nl;

                // ------------------------------------------------
                // Solve linear systems
                auto spp = pEqn.solve(mesh.solver(p.select(piso.finalInnerIter())));
                auto devSpp = devpEqn.solve(p.select(piso.finalInnerIter()));

                // ------------------------------------------------
                // Compare residuals after p linear system solution
                scalar initialResidualError = std::abs(spp.initialResidual()-devSpp.initialResidual());
                printfIfVerbose("FOAM initial residual   : %23.16e\nDevice initial residual : %23.16e\nDifference              : %23.16e\n",
                    spp.initialResidual(), devSpp.initialResidual(), initialResidualError);
                Info << "\tInitial residual test for iteration " << U.timeIndex() << ": "
                    << testPassedWord(initialResidualError, spp.initialResidual(), devSpp.initialResidual(), 1.0 / (1<<29)) << nl << nl;
                scalar finalResidualError = std::abs(spp.finalResidual()-devSpp.finalResidual());
                printfIfVerbose("FOAM final residual   : %23.16e\nDevice final residual : %23.16e\nDifference            : %23.16e\n",
                    spp.finalResidual(), devSpp.finalResidual(), finalResidualError);
                Info << "\tFinal residual test for iteration " << U.timeIndex() << ": "
                    << testPassedWord(finalResidualError, spp.initialResidual(), devSpp.initialResidual(), 1.0 / (1<<29)) << nl << nl;

                // ------------------------------------------------
                // Compare p after linear system solution
                InfoIfVerbose << "p after linear system solution at iteration " << U.timeIndex() << ":" << nl << nl;
                compareDeviceVolumeFields<deviceField, scalar>(p, devp, verbose, true);
                InfoIfVerbose << nl;

                if (piso.finalNonOrthogonalIter())
                {

                    // ------------------------------------------------
                    // Correct fluxes
                    phi = phiHbyA - pEqn.flux();
                    devphi = devPhiHbyA - devpEqn.flux();

                    // ------------------------------------------------
                    // Compare phi after correcting fluxes
                    InfoIfVerbose << "phi after correcting fluxes at iteration " << U.timeIndex() << ":" << nl << nl;
                    compareDeviceSurfaceFields<deviceField, scalar>(phi, devphi, verbose, true);
                    InfoIfVerbose << nl;

                }
            }

            // ------------------------------------------------
            // Correct fluxes
            U = HbyA - rAU*fvc::grad(p);
            devU = devHbyA - devrAU*devicefvc::grad(devp);

            // ------------------------------------------------
            // Compare U after correcting fluxes
            InfoIfVerbose << "U after correcting fluxes at iteration " << U.timeIndex() << ":" << nl << nl;
            compareDeviceVolumeFields<deviceField, vector>(U, devU, verbose, true);
            InfoIfVerbose << nl;

            // ------------------------------------------------
            // Correct boundary conditions
            U.correctBoundaryConditions();
            devU.correctBoundaryConditions();

            // ------------------------------------------------
            // Compare U after correcting boundary conditions
            InfoIfVerbose << "U after correcting boundary conditions at iteration " << U.timeIndex() << ":" << nl << nl;
            compareDeviceVolumeFields<deviceField, vector>(U, devU, verbose, true);
            InfoIfVerbose << nl;

        }

        deviceTurb->correct();
        turbulence->correct();
        // runTime.write();
        InfoIfVerbose << "device Pool occupancy: " << devPool->occupancy() << nl << nl;
        // runTime.printExecutionTime(Info);
    }

    Info << "device Pool Max Occupancy: "; printf("%llu", devPool->maxOccupancy());
    Info << " / "; printf("%llu", devPool->size()); Info << " [bytes]" << nl << nl;

    InfoIfVerbose << "End\n" << endl;

    return 0;
}

// ************************************************************************* //

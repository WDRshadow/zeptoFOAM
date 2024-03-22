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
    icoFoam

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
#include "deviceConstrainHbyA.H"
#include "deviceAdjustPhi.H"
#include "deviceConstrainPressure.H"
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

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

int main(int argc, char *argv[])
{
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

    // * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

    // Compute memory pool required size
    uint64 bytesRequired = std::min(131072 + 2048LLU*mesh.nCells(), 60129542144ULL);

    Info << "Creating device memory pool" << nl << nl;
    zeptoFoamInit zeptoFoamCore(bytesRequired);
    fixedSizeMemoryPool* devPool = zeptoFoamCore.device_pool();

    Info << "Copying mesh..." << nl << nl;
    deviceMesh<deviceField> devMesh(mesh);

    Info << "Copying Pressure field..." << nl << nl;
    deviceVolumeField<deviceField, scalar> devp("p", devMesh, p);

    Info << "Copying Velocity field..." << nl << nl;
    deviceVolumeField<deviceField, vector> devU("U", devMesh, U);

    Info << "Copying Dynamic Viscosity field..." << nl << nl;
    deviceVolumeField<deviceField, scalar> devnu("nu", devMesh, viscosity);

    Info << "Copying phi field..." << nl << nl;
    deviceSurfaceField<deviceField, scalar> devphi("phi", devMesh, phi);

    // * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

    Info<< "\nStarting time loop\n" << endl;

    while (runTime.loop())
    {
        Info<< "Time = " << runTime.timeName() << nl << endl;

        #include "CourantNo.H"

        // Momentum predictor

        deviceFvMatrix<deviceField, vector> UEqn
        (
              devicefvm::ddt<deviceField, vector>(devU)
            + devicefvm::div<deviceField, vector>(devphi, devU)
            - devicefvm::laplacian<deviceField, vector, scalar>(devnu, devU)
        );
        solve(UEqn == -devicefvc::grad(devp));

        // --- PISO loop
        while (piso.correct())
        {
            deviceVolumeField<deviceField, scalar> rAU(UEqn.A().ref().reciprocal());
            deviceVolumeField<deviceField, vector> HbyA(constrainHbyA(rAU*UEqn.H(), devU, devp));
            deviceSurfaceField<deviceField, scalar> phiHbyA
            (
                "phiHbyA",
                devicefvc::flux(HbyA)
              + devicefvc::interpolate(rAU)*devicefvc::ddtCorr(devU, devphi)
            );

            adjustPhi(phiHbyA, devU, devp);

            // Update the pressure BCs to ensure flux consistency
            constrainPressure(devp, devU, phiHbyA, rAU);

            // Non-orthogonal pressure corrector loop
            while (piso.correctNonOrthogonal())
            {
                // Pressure corrector
                deviceFvMatrix<deviceField, scalar> pEqn
                (
                    devicefvm::laplacian<deviceField, scalar, scalar>(rAU, devp) == devicefvc::div(phiHbyA)
                );

                pEqn.setReference(pRefCell, pRefValue);

                pEqn.solve(p.select(piso.finalInnerIter()));

                if (piso.finalNonOrthogonalIter())
                {
                    devphi = phiHbyA - pEqn.flux();
                }
            }

            // #include "continuityErrs.H"

            devU = HbyA - rAU*devicefvc::grad(devp);
            devU.correctBoundaryConditions();
        }

        runTime.write();

        Info << "device Pool occupancy: " << devPool->occupancy() << nl << nl;

        runTime.printExecutionTime(Info);
    }

    Info << "device Pool Max Occupancy: "; printf("%llu", devPool->maxOccupancy());
    Info << " / "; printf("%llu", devPool->size()); Info << " [bytes]" << nl << nl;

    Info << "End\n" << endl;

    return 0;
}

// ************************************************************************* //

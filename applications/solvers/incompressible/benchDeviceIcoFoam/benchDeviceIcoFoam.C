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
#include "deviceGeometricField.H"
#include "deviceFvMatrix.H"
#include "deviceFvMatricesFwd.H"
#include "devicefvm.H"
#include "devicefvc.H"

#include "benchmarkStuff.H"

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
    uint64_t bytesRequired = std::min(131072 + 2048LLU*mesh.nCells(), 60129542144ULL);

    Info << "Creating device memory pool" << nl << nl;
    zeptoFoamInit zeptoFoamCore(bytesRequired);
    MemoryPool* devPool = zeptoFoamCore.device_pool();

    Info << "Copying mesh..." << nl << nl;
    deviceMesh devMesh(mesh);

    Info << "Copying Pressure field..." << nl << nl;
    deviceVolScalarField devp("p", devMesh, p);

    Info << "Copying Dynamic Viscosity field..." << nl << nl;
    deviceVolScalarField devnu("nu", devMesh, nu);

    Info << "Copying phi field..." << nl << nl;
    deviceSurfaceScalarField devphi("phi", devMesh, phi);

    Info << "Copying Velocity field..." << nl << nl;
    deviceVolVectorField devU("U", devMesh, U);
    devU.boundaryField().setUpInletOutlet(devphi, pTraits<vector>::zero);

    // * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

    // benchmark macro to initi vars
    init_icofoam_bench_vars()

    Info<< "\nStarting time loop\n" << endl;

    while (runTime.loop())
    {
        Info<< "Time = " << runTime.timeName() << nl << endl;

        //#include "CourantNo.H"

        // Momentum predictor
        benchmark(matrixU,
            deviceFvVectorMatrix UEqn
            (
                devicefvm::ddt(devU)
                + devicefvm::div(devphi, devU)
                - devicefvm::laplacian(devnu, devU)
            );
            cudaDeviceSynchronize();
        )

        benchmark(matrixUpredictor,
            auto tmp = (UEqn == -devicefvc::grad(devp)); 
            cudaDeviceSynchronize();
        )
        benchmark(solveU,
            solve(tmp);
            cudaDeviceSynchronize();
        )

        // --- PISO loop
        while (piso.correct())
        {
            start_piso = hrc::now();

            deviceVolScalarField rAU(UEqn.A().ref().reciprocal());
            deviceVolVectorField HbyA(constrainHbyA(rAU*UEqn.H(), devU, devp));
            deviceSurfaceScalarField phiHbyA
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
                benchmark(matrixP,
                    deviceFvScalarMatrix pEqn
                    (
                        devicefvm::laplacian(rAU, devp) == devicefvc::div(phiHbyA)
                    );
                    cudaDeviceSynchronize();
                )

                pEqn.setReference(pRefCell, pRefValue);

                benchmark(solveP,
                    pEqn.solve(p.select(piso.finalInnerIter()));
                    cudaDeviceSynchronize();
                )

                if (piso.finalNonOrthogonalIter())
                {
                    devphi = phiHbyA - pEqn.flux();
                }
            }

            // #include "continuityErrs.H"

            devU = HbyA - rAU*devicefvc::grad(devp);
            devU.correctBoundaryConditions();
            
	    cudaDeviceSynchronize();
            end_piso = hrc::now();
            time_piso = end_piso - start_piso;
            PisoLoop.push_back(time_piso);
        }
        //runTime.write();

        Info << "device Pool occupancy: " << devPool->occupancy() << nl << nl;

        runTime.printExecutionTime(Info);
    }

    Info
        << "device Pool Max Occupancy: " << devPool->maxOccupancy()
        << " / " << devPool->size() << " [bytes]" << nl;

    print_means()

    Info << "End\n" << endl;
    
    std::cout<<"matrix P duration"<<std::endl;
    for (auto &&v : matrixP)
    {
        std::cout<<v<<std::endl;
    }
    return 0;
}

// ************************************************************************* //

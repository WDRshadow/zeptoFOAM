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

    // * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

    // Compute memory pool required size
    uint64 bytesRequired = 131072 + 2 * 1024 * mesh.nCells();

    InfoIfVerbose << "Creating device memory pool" << nl << nl;
    zeptoFoamInit zeptoFoamCore(bytesRequired);
    deviceMemoryPool* devPool = zeptoFoamCore.device_pool();

    InfoIfVerbose << "Copying mesh..." << nl << nl;
    deviceMesh<deviceField> devMesh(mesh);

    InfoIfVerbose << "Copying Pressure field..." << nl << nl;
    deviceVolumeField<deviceField, scalar> devp("p", devMesh, p);

    InfoIfVerbose << "Copying Velocity field..." << nl << nl;
    deviceVolumeField<deviceField, vector> devU("U", devMesh, U);

    InfoIfVerbose << "Copying Dynamic Viscosity field..." << nl << nl;
    deviceVolumeField<deviceField, scalar> devnu("nu", devMesh, viscosity);

    InfoIfVerbose << "Copying phi field..." << nl << nl;
    deviceSurfaceField<deviceField, scalar> devphi("phi", devMesh, phi);

    // * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

    InfoIfVerbose<< "\nStarting time loop\n" << endl;

    while (runTime.loop())
    {
        InfoIfVerbose<< "Time = " << runTime.timeName() << nl << endl;

        #include "CourantNo.H"

        // ================================================================================================
        // Momentum predictor

        // ------------------------------------------------
        // Solve FOAM iteration
        fvVectorMatrix UEqn
        (
            fvm::ddt(U)
          + fvm::div(phi, U)
          - fvm::laplacian(nu, U)
        );
        auto sp = UEqn.solve();

        // ------------------------------------------------
        // Solve iteration on device
        deviceFvMatrix<deviceField, vector> devUEqn
        (
              devicefvm::ddt<deviceField, vector>(devU)
            + devicefvm::div<deviceField, vector>(devphi, devU)
            - devicefvm::laplacian<deviceField, vector, scalar>(devnu, devU)
            == devicefvc::grad(devp)
        );
        auto devSp = devUEqn.solve();

        // ------------------------------------------------
        // Compare results

        for (label cmpt = 0; cmpt < 3; ++cmpt)
        {
            scalar initialResidualError = std::abs(sp.initialResidual()[cmpt]-devSp.initialResidual()[cmpt]);
            InfoIfVerbose << "For component " <<  cmpt << ": " << endl;
            printfIfVerbose("FOAM initial residual   : %23.16e\nDevice initial residual : %23.16e\nDifference              : %23.16e\n",
                sp.initialResidual()[cmpt], devSp.initialResidual()[cmpt], initialResidualError);
            Info << "\tInitial residual test for iteration " << U.timeIndex() << " of component " << cmpt << ": "
                << testPassedWord(initialResidualError, sp.initialResidual()[cmpt], devSp.initialResidual()[cmpt], 1.0 / (1<<29)) << nl << nl;
        }

        // Error estimate (internal)
        vector* checkVecPtr;
        scalar  fldError = 0;
        scalar  hstL2Norm = 0;
        scalar  devL2Norm = 0;
        InfoIfVerbose << "\tChecking U internal field at iteration " << U.timeIndex() << ": " << nl;
        checkVecPtr = new vector[devMesh.nCells()];
        devU.internalField().copyOut(checkVecPtr);
        for (label celli = 0; celli < devMesh.nCells(); ++celli)
        {
            scalar tmpVal1 = 0;
            scalar tmpVal2 = 0;
            scalar tmpVal3 = 0;
            for (label cmpt = 0; cmpt < 3; ++cmpt)
            {
                tmpVal1 += std::pow(checkVecPtr[celli][cmpt] - U[celli][cmpt], 2);
                tmpVal2 += std::pow(U[celli][cmpt], 2);
                tmpVal3 += std::pow(checkVecPtr[celli][cmpt], 2);
            }
            fldError  += std::sqrt(tmpVal1);
            hstL2Norm += std::sqrt(tmpVal2);
            devL2Norm += std::sqrt(tmpVal3);
        }
        printfIfVerbose("\t\t OpenFOAM U (L1 Norm): %23.16e\n", hstL2Norm);
        printfIfVerbose("\t\tzeptoFOAM U (L1 Norm): %23.16e\n", devL2Norm);
        printfIfVerbose("\t\tTotal error (L1 Norm): %23.16e\n", fldError);
        Info << "\tU internal field test for iteration " << U.timeIndex() << ": "
             << testPassedWord(fldError, hstL2Norm, devL2Norm, 1.0 / (1<<29)) << nl << nl;
        delete [] checkVecPtr;

        // Error estimate (patches)
        for (label patchi = 0; patchi < U.boundaryField().size(); ++patchi)
        {
            fldError  = 0;
            hstL2Norm = 0;
            devL2Norm = 0;
            InfoIfVerbose << "\tChecking U patch " << patchi << " at iteration " << U.timeIndex() << ": " << nl;
            checkVecPtr = new vector[U.boundaryField()[patchi].size()];
            devU.boundaryField()[patchi].copyOut(checkVecPtr);
            for (label facei = 0; facei < U.boundaryField()[patchi].size(); ++facei)
            {
                scalar tmpVal1 = 0;
                scalar tmpVal2 = 0;
                scalar tmpVal3 = 0;
                for (label cmpt = 0; cmpt < 3; ++cmpt)
                {
                    tmpVal1 += std::pow(checkVecPtr[facei][cmpt] - U.boundaryField()[patchi].cdata()[facei][cmpt], 2);
                    tmpVal2 += std::pow(U.boundaryField()[patchi].cdata()[facei][cmpt], 2);
                    tmpVal3 += std::pow(checkVecPtr[facei][cmpt], 2);
                }
                fldError  += std::sqrt(tmpVal1);
                hstL2Norm += std::sqrt(tmpVal2);
                devL2Norm += std::sqrt(tmpVal3);
            }
            printfIfVerbose("\t\t OpenFOAM U (L1 Norm): %23.16e\n", hstL2Norm);
            printfIfVerbose("\t\tzeptoFOAM U (L1 Norm): %23.16e\n", devL2Norm);
            printfIfVerbose("\t\tTotal error (L1 Norm): %23.16e\n", fldError);
            Info << "\tU patch " << patchi << " test for iteration " << U.timeIndex() << ": "
                 << testPassedWord(fldError, hstL2Norm, devL2Norm, 1.0 / (1<<29)) << nl << nl;
            delete [] checkVecPtr;
        }
        InfoIfVerbose << nl;

        for (label cmpt = 0; cmpt < 3; ++cmpt)
        {
            scalar finalResidualError = std::abs(sp.finalResidual()[cmpt]-devSp.finalResidual()[cmpt]);
            Info << "For component " <<  cmpt << ": " << endl;
            printfIfVerbose("FOAM final residual   : %23.16e\nDevice final residual : %23.16e\nDifference            : %23.16e\n",
                sp.finalResidual()[cmpt], devSp.finalResidual()[cmpt], finalResidualError);
            Info << "\tFinal residual test for iteration " << U.timeIndex() << ": "
                << testPassedWord(finalResidualError, sp.initialResidual()[cmpt], devSp.initialResidual()[cmpt], 1.0 / (1<<29)) << nl << nl;
        }

        // ================================================================================================
        // --- PISO loop
        // while (piso.correct())
        if (false)
        {
            deviceVolumeField<deviceField, scalar> rAU(devUEqn.A().ref().reciprocal());
            deviceVolumeField<deviceField, vector> HbyA(constrainHbyA(devUEqn.H(), devU, devp));

            // Non-orthogonal pressure corrector loop
            while (piso.correctNonOrthogonal())
            {

            }
        }

        /* runTime.write();
        Info << "device Pool occupancy: " << devPool->occupancy() << nl << nl;
        runTime.printExecutionTime(Info); */
    }

    InfoIfVerbose << "device Pool Max Occupancy: " << static_cast<label>(devPool->maxOccupancy())
                  << " / " << static_cast<label>(devPool->size()) << " [bytes]" << nl << nl;
    InfoIfVerbose << "End\n" << endl;

    return 0;
}

// ************************************************************************* //

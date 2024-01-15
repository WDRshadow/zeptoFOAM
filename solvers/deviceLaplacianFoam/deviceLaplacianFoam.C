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

#include "fvCFD.H"
#include "simpleControl.H"
#include "fvOptions.H"
#include <cstdio>

#include "zeptoFoamInit.H"
#include "deviceMesh.H"
#include "deviceVolumeField.H"
#include "deviceSurfaceField.H"
#include "deviceFvMatrix.H"
#include "deviceFvMatricesFwd.H"
#include "devicefvm.H"
#include "devicefvc.H"
#include "deviceCsrMatrix.H"

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

int main(int argc, char *argv[])
{
    argList::addNote
    (
        "Steady-state solver for incompressible, turbulent flows."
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
    uint64 bytesRequired = 131072 + 1024 * mesh.nCells();

    Info << "Creating device memory pool" << nl << nl;
    zeptoFoamInit zeptoFoamCore(bytesRequired);
    deviceMemoryPool* devPool = zeptoFoamCore.device_pool();

    Info << "Copying mesh..." << nl << nl;
    deviceMesh<deviceField> devMesh(mesh);

    Info << "Copying Temperature field..." << nl << nl;
    deviceVolumeField<deviceField, scalar> devT("T", devMesh, T);

    Info << "Copying Diffusivity field..." << nl << nl;
    deviceVolumeField<deviceField, scalar> devDT("DT", devMesh, diffusivity);

    Info<< "\nStarting time loop\n" << endl;

    while (simple.loop())
    {
        Info<< "Time = " << runTime.timeName() << nl << endl;

        deviceFvMatrix<deviceField, scalar> TEqn
        (
            devicefvm::ddt<deviceField, scalar>(devT) -
            devicefvm::laplacian<deviceField, scalar, scalar>(devDT, devT)
        );
        TEqn.solve();

        runTime.write();

        Info << "device Pool occupancy: " << devPool->occupancy() << nl << nl;

        runTime.printExecutionTime(Info);

        /*Info << "Test conversion LDU2CSR" << nl;

        deviceCsrMatrix<deviceField> testCsrMatrix(TEqn);
        testCsrMatrix.applyPermutation();

        label* tmp = new label[testCsrMatrix.colIndices().size()];
        Info << endl << "================================================================================================" << endl;
        Info << endl << "Number of cells: " << TEqn.mesh().nCells() << endl;
        Info << endl << "Number of internal faces: " << TEqn.mesh().nInternalFaces() << endl;
        Info << endl << "Number of non zeros: " << testCsrMatrix.colIndices().size() << endl;
        /*Info << endl << "Owner:" << endl;
        TEqn.mesh().owner().copyOut(tmp, TEqn.mesh().owner().size());
        for (int ii = 0; ii < TEqn.mesh().owner().size(); ii++)
        {
            printf("%d ", tmp[ii]);
        }
        Info <<endl;
        Info << endl << "Neighbour:" << endl;
        TEqn.mesh().neighbour().copyOut(tmp, TEqn.mesh().neighbour().size());
        for (int ii = 0; ii < TEqn.mesh().neighbour().size(); ii++)
        {
            printf("%d ", tmp[ii]);
        }*/
        /*Info << endl << "Collumn indices:" << endl;
        testCsrMatrix.colIndices().copyOut(tmp, testCsrMatrix.colIndices().size());
        for (int ii = 0; ii < testCsrMatrix.colIndices().size(); ii++)
        {
            printf("%d ", tmp[ii]);
        }
        Info <<endl;
        Info << endl << "length of owner start vector: " << testCsrMatrix.ownerStart().size() << endl;
        Info << endl << "Owner start vector:" << endl;
        testCsrMatrix.ownerStart().copyOut(tmp, testCsrMatrix.ownerStart().size());
        for (int ii = 0; ii < testCsrMatrix.ownerStart().size(); ii++)
        {
            printf("%d ", tmp[ii]);
        }
        delete [] tmp;
        Info << endl << "================================================================================================" << endl;*/

        /*scalar* tmp2 = new scalar[testCsrMatrix.colIndices().size()];
        Info << endl << "Diag:" << endl << endl;
        TEqn.diag().copyOut(tmp2, TEqn.diag().size());
        for (int ii = 0; ii < TEqn.diag().size(); ii++)
        {
            printf("%1.10e ", tmp2[ii]);
        }
        Info <<endl;
        Info << endl << "Upper:" << endl << endl;
        TEqn.upper().copyOut(tmp2, TEqn.upper().size());
        for (int ii = 0; ii < TEqn.upper().size(); ii++)
        {
            printf("%1.10e ", tmp2[ii]);
        }
        Info <<endl;
        Info << endl << "Lower:" << endl << endl;
        TEqn.lower().copyOut(tmp2, TEqn.lower().size());
        for (int ii = 0; ii < TEqn.lower().size(); ii++)
        {
            printf("%1.10e ", tmp2[ii]);
        }
        Info <<endl;
        Info << endl << "CSR values:" << endl << endl;
        testCsrMatrix.values().copyOut(tmp2, testCsrMatrix.values().size());
        for (int ii = 0; ii < testCsrMatrix.values().size(); ii++)
        {
            printf("%1.10e ", tmp2[ii]);
        }
        delete [] tmp2;
        Info << endl << "================================================================================================" << endl;*/
        
    }

    Info << "device Pool Max Occupancy: " << static_cast<label>(devPool->maxOccupancy())
         << " / " << static_cast<label>(devPool->size()) << " [bytes]" << nl << nl;
    Info << "End\n" << endl;

    return 0;
}

// ************************************************************************* //

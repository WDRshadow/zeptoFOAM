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
    deviceLaplacianFoam

Group
    grpBasicSolvers

Description
    Laplace equation solver for a scalar quantity solve on a device.

    \heading Solver details
    The solver is applicable to, e.g. for thermal diffusion in a solid.  The
    equation is given by:

    \f[
        \ddt{T}  = \div \left( D_T \grad T \right)
    \f]

    Where:
    \vartable
        T     | Scalar field which is solved for, e.g. temperature
        D_T   | Diffusion coefficient
    \endvartable

    \heading Required fields
    \plaintable
        T     | Scalar field which is solved for, e.g. temperature
    \endplaintable

\*---------------------------------------------------------------------------*/

#include "fixedSizeMemoryPool.H"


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

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

int main(int argc, char *argv[])
{
    argList::addNote
    (
        "Laplace equation solver for a scalar quantity."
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
    uint64 bytesRequired = 131072 + 1024 * uint64(mesh.nCells());

    Info << "Creating device memory pool" << nl << nl;
    zeptoFoamInit zeptoFoamCore(bytesRequired);
    fixedSizeMemoryPool* devPool = zeptoFoamCore.device_pool();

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

    }

    Info << "device Pool Max Occupancy: " << static_cast<label>(devPool->maxOccupancy())
         << " / " << static_cast<label>(devPool->size()) << " [bytes]" << nl << nl;
    Info << "End\n" << endl;

    return 0;
}

// ************************************************************************* //

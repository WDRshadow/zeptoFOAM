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
    uint64 bytesRequired = 131072 + 1024 * mesh.nCells();

    Info << "Creating device memory pool" << nl << nl;
    zeptoFoamInit zeptoFoamCore(bytesRequired);
    deviceMemoryPool* device_pool = zeptoFoamCore.device_pool();

    Info << "Copying mesh..." << nl << nl;
    deviceMesh<deviceField> GPUMesh( mesh );

    Info << "Copying Temperature field..." << nl << nl;
    deviceVolumeField<deviceField, scalar> GPU_T( "T", GPUMesh, T );

    Info << "Copying Pressure field..." << nl << nl;
    deviceVolumeField<deviceField, scalar> GPU_p( "p", GPUMesh, p );

    Info << "Copying Velocity field..." << nl << nl;
    deviceVolumeField<deviceField, vector> GPU_U( "U", GPUMesh, U );

    Info << "Copying Dynamic Viscosity field..." << nl << nl;
    deviceVolumeField<deviceField, scalar> GPU_nu( "nu", GPUMesh, viscosity);

    Info << "Copying Diffusivity field..." << nl << nl;
    deviceVolumeField<deviceField, scalar> GPU_DT( "DT", GPUMesh, diffusivity);

    Info << "Copying phi field..." << nl << nl;
    deviceSurfaceField<deviceField, scalar> GPU_phi( "phi", GPUMesh, phi );

    Info<< "\nStarting time loop\n" << endl;

    while (simple.loop())
    {
        Info<< "Time = " << runTime.timeName() << nl << endl;

        deviceFvMatrix<deviceField, scalar> TEqn
        (
            devicefvm::ddt<deviceField, scalar>(GPU_T) -
            devicefvm::laplacian<deviceField, scalar, scalar>(GPU_DT, GPU_T)
      // ==
      //   fvOptions(T)
        );
        TEqn.solve();

        // deviceFvMatrix<deviceField, vector> UEqn
        // (
        //    //devicefvm::ddt<deviceField, vector>(GPU_U) -
        //        devicefvm::laplacian<deviceField, vector, scalar>(GPU_DT, GPU_U)
      // ==
      //   fvOptions(T)
        // );
        // UEqn.solve();
        runTime.write();

        Info << "device Pool occupancy: " << device_pool->occupancy() << nl << nl;

        runTime.printExecutionTime(Info);
    }
    tmp
    <
        deviceVolumeField
        <deviceField, typename outerProduct<vector, scalar>::type>
    > gradField = devicefvc::grad
    (
        GPU_T
    );

    Info << "device Pool Max Occupancy: " << static_cast<label>(device_pool->maxOccupancy()) << " / " << static_cast<label>(device_pool->size()) << " [bytes]" << nl << nl;
    Info << "End\n" << endl;

    return 0;
}

// ************************************************************************* //

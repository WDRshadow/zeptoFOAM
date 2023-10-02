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
    gpuSimpleFoam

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
#include "singlePhaseTransportModel.H"
#include "turbulentTransportModel.H"
#include "simpleControl.H"
#include "fvOptions.H"
#include <cstdio>
#include "deviceMesh.H"
#include "deviceVolumeField.H"
#include "deviceSurfaceField.H"
#include "CPUMemoryPool.H"
// #include "deviceBoundaryMesh.H"
#ifdef HAVE_CUDA
#include "CUDAMemoryPool.H"
#include "test.cuh"
#endif
#include "deviceFvMatrix.H"
#include "deviceFvMatricesFwd.H"
#include "devicefvm.H"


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
    #include "createControl.H"
    #include "createFields.H"
    // #include "initContinuityErrs.H"

    // turbulence->validate();

    // * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

    Info << "Number of mesh points. " << mesh.nPoints() << nl;
    Info << "Number of mesh edges. " << mesh.nEdges() << nl;
    Info << "Number of mesh faces. " << mesh.nFaces() << nl;
    Info << "Number of mesh cells. " << mesh.nCells() << nl;
    Info << "Number of internal faces. " << mesh.nInternalFaces() << nl;
    Info << "Number of boundary faces (== nFaces - nInternalFaces) " << mesh.nBoundaryFaces() << nl;
    Info << "Points not on boundary. " << mesh.nInternalPoints() << nl;
    Info << "Internal edges (whatever) " << mesh.nInternal0Edges() << nl;
    Info << "Internal edges using 0 or 1 boundary point. " << mesh.nInternal1Edges() << nl;
    mesh.printAllocated();

#ifdef HAVE_CUDA
    typedef CUDAMemoryPool deviceMemoryPool;
#else
    typedef CPUMemoryPool deviceMemoryPool;
#endif

    // Compute memory pool required size
    uint64 bytesRequired = 0;
    bytesRequired += deviceMeshSize( mesh );
    bytesRequired += deviceVolumeFieldSize <scalar>( mesh ); // Pressure
    bytesRequired += deviceVolumeFieldSize <vector>( mesh ); // Velocity
    bytesRequired += deviceSurfaceFieldSize<scalar>( mesh ); // phi

    Info << nl << "Creating Memory pool" << nl;
    CPUMemoryPool pool(bytesRequired);
    Info << "Creating GPU Memory pool" << nl << nl;
    deviceMemoryPool pool_GPU(bytesRequired);

    Info << "       Pool occupancy: " << pool.occupancy()     << nl;
    Info << "device Pool occupancy: " << pool_GPU.occupancy() << nl << nl;

    Info << "Copying mesh..." << nl << nl;
    deviceMesh<deviceMemoryPool> GPUMesh( mesh, pool_GPU );

    Info << "       Pool occupancy: " << pool.occupancy()     << nl;
    Info << "device Pool occupancy: " << pool_GPU.occupancy() << nl << nl;

    Info << "Copying Pressure field..." << nl << nl;
    deviceVolumeField<deviceMemoryPool, scalar> GPU_p( "p", pool_GPU, GPUMesh, p );
    Info << "Copying Velocity field..." << nl << nl;
    deviceVolumeField<deviceMemoryPool, vector> GPU_U( "U", pool_GPU, GPUMesh, U );
    Info << "Copying phi field..." << nl << nl;
    deviceSurfaceField<deviceMemoryPool, scalar> GPU_phi( "phi", pool_GPU, GPUMesh, phi );

    // Testing the copy of mesh data
    #include "DBG_testMeshCopy.C"

    // Testing the copy of field data
    #include "DBG_testFieldCopy.C"

    // Testing the copyIn and copyOut functions
    #include "DBG_testCopyInCopyOut.C"

    // Extracting boundary info from OpenFOAM data structures
    #include "DBG_OpenFOAMBoundaryConditions.C"

/*
    deviceField Ugpu;
    Ugpu.copy(Ucpu);
    deviceField p;
    gpuVectorMatrix Ueqn;
    gpuScalarMatrix peqn;
*/

    Info<< "Reading diffusivity DT\n" << endl;

    volScalarField nu
    (
        IOobject
        (
            "DT",
            runTime.timeName(),
            mesh,
            IOobject::READ_IF_PRESENT,
            IOobject::AUTO_WRITE
        ),
        mesh,
        dimensionedScalar(dimViscosity, Zero)
    );

    if (!nu.headerOk())
    {
        IOdictionary transportProperties
        (
            IOobject
            (
                "transportProperties",
                runTime.constant(),
                mesh,
                IOobject::MUST_READ_IF_MODIFIED,
                IOobject::NO_WRITE
            )
        );
        nu = dimensionedScalar("nu", dimViscosity, transportProperties);
    }

    Info<< "\nStarting time loop\n" << endl;

    while (simple.loop())
    {
        Info<< "Time = " << runTime.timeName() << nl << endl;

        deviceFvScalarMatrix TEqn
        (
          //   fvm::ddt(T) -
            devicefvm::laplacian(nu, p)
	  // == 
	  //   fvOptions(T)
        );

        runTime.write();

        runTime.printExecutionTime(Info);
    }

    Info<< "End\n" << endl;

    return 0;
}

// ************************************************************************* //

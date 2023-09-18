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
#include "CPUMemoryPool.H"
#include "CUDAMemoryPool.H"
#include <cstdio>
#include "test.cuh"
#include "DeviceMirrorMesh.H"
#include "DeviceMirrorVolumeField.H"
#include "DeviceMirrorSurfaceField.H"
// #include "DeviceMirrorBoundaryMesh.H"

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
    Info << "Internal edges using 0,1 or 2 boundary points. " << mesh.nInternalEdges() << nl << nl;
    mesh.printAllocated();

    // Compute memory pool required size
    uint64 bytesRequired = 0;
    bytesRequired += DeviceMirrorMeshSize( mesh );
    bytesRequired += DeviceMirrorVolumeFieldSize <scalar>( mesh ); // Pressure
    bytesRequired += DeviceMirrorVolumeFieldSize <vector>( mesh ); // Velocity
    bytesRequired += DeviceMirrorSurfaceFieldSize<scalar>( mesh ); // phi

    Info << nl << "Creating Memory pool" << nl;
    CPUMemoryPool pool(bytesRequired);
    Info << "Creating GPU Memory pool" << nl << nl;
    CUDAMemoryPool pool_GPU(bytesRequired);

    Info << "    Pool occupancy: " << pool.occupancy()     << nl;
    Info << "GPU Pool occupancy: " << pool_GPU.occupancy() << nl << nl;

    Info << "Copying mesh..." << nl << nl;
    DeviceMirrorMesh<CUDAMemoryPool> GPUMesh( mesh, pool_GPU );

    Info << "    Pool occupancy: " << pool.occupancy()     << nl;
    Info << "GPU Pool occupancy: " << pool_GPU.occupancy() << nl << nl;

    Info << "Copying Pressure field..." << nl << nl;
    DeviceMirrorVolumeField<CUDAMemoryPool, scalar> GPU_p( "p", pool_GPU, GPUMesh, p );
    Info << "Copying Velocity field..." << nl << nl;
    DeviceMirrorVolumeField<CUDAMemoryPool, vector> GPU_U( "U", pool_GPU, GPUMesh, U );
    Info << "Copying phi field..." << nl << nl;
    DeviceMirrorSurfaceField<CUDAMemoryPool, scalar> GPU_phi( "phi", pool_GPU, GPUMesh, phi );

    // Testing the copy of mesh data
    #include "DBG_testMeshCopy.C"

    Info << nl << nl;

    // Testing the copy of field data
    #include "DBG_testFieldCopy.C"

    // Output mesh boundary data
    Info << nl << "Boundary patch names:" << nl;
    for (int ii = 0; ii < mesh.boundaryMesh().names().size(); ii++)
        Info << "\t" << (ii + 1) << ": " << mesh.boundaryMesh().names()[ii] << nl;
    Info << nl << "Boundary patch types:" << nl;
    for (int ii = 0; ii < mesh.boundaryMesh().types().size(); ii++)
        Info << "\t" << (ii + 1) << ": " << mesh.boundaryMesh().types()[ii] << nl;
    Info << nl << "Boundary patch patch starting cells:" << nl;
    for (int ii = 0; ii < mesh.boundaryMesh().patchStarts().size(); ii++)
        Info << "\t" << (ii + 1) << ": " << *(mesh.boundaryMesh().patchStarts().cdata()+ii) << nl;
    Info << nl << "Boundary patch patch cell ranges:" << nl;
    for (int ii = 0; ii < mesh.boundaryMesh().patchRanges().size(); ii++)
        Info << "\t" << (ii + 1) << ": " << mesh.boundaryMesh().patchRanges()[ii].begin_value() << " to "
                                         << mesh.boundaryMesh().patchRanges()[ii].end_value()   << nl;
    // Info << "Boundary patch patch group names:" << nl;
    // Info << mesh.boundaryMesh().groupNames() << nl << nl;

    // Info << nl << "Copying boundary information..." << nl << nl;
    // DeviceMirrorBoundaryMesh GPU_boundaryMesh( mesh );
    // DeviceMirrorBoundaryMesh& GPU_boundaryMesh = (DeviceMirrorBoundaryMesh&) GPUMesh.boundaryMesh();
    Info << nl << "Already copied boundary information..." << nl << nl;
    for (int ii = 0; ii < GPUMesh.boundaryMesh().size(); ii++)
        Info << GPUMesh.boundaryMesh()[ii].name()  << "; " << GPUMesh.boundaryMesh()[ii].type() << "; (" <<
                GPUMesh.boundaryMesh()[ii].begin() << ", " << GPUMesh.boundaryMesh()[ii].end()  << ")"   << nl;

/*
    gpuField Ugpu;
    Ugpu.copy(Ucpu);
    gpuField p;
    gpuVectorMatrix Ueqn;
    gpuScalarMatrix peqn;
*/

    // Initialize fields as null on host and copy to device
    for ( int ii = 0; ii < mesh.nCells(); ii++ )
    {
        U.data()[ii][0] =   0.0;
        U.data()[ii][1] =   0.0;
        U.data()[ii][2] =   0.0;
        p.data()[ii]    =   0.0;
    }
    GPU_p.cellValuesCopyIn();
    GPU_U.cellValuesCopyIn();

    // Initialize fields as a Taylor-Green vortex (2D) on device and copy to host
    taylorGreen_wrapper
    (
        (int)            mesh.nCells(),
        (const double *) GPUMesh.cCentres(),
        (double *)       GPU_p.cellValues(),
        (double *)       GPU_U.cellValues()
    );
    GPU_p.cellValuesCopyOut();
    GPU_U.cellValuesCopyOut();

    Info<< "\nStarting time loop\n" << endl;

    while (simple.loop())
    {
        Info<< "Time = " << runTime.timeName() << nl << endl;

        runTime.write();

        runTime.printExecutionTime(Info);
    }

    Info<< "End\n" << endl;

    return 0;
}

// ************************************************************************* //

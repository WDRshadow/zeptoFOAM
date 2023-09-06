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
    // #include "createFields.H"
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
    Info << "Internal edges using 0,1 or 2 boundary points. " << mesh.nInternalEdges() << nl;
    mesh.printAllocated();
    const vector* ccentres = mesh.cellCentres().cdata();
    Info << ccentres[0][0] << nl;
    printf("%llu - %llu\n", &ccentres[0], &ccentres[0][0]);


    Info << "Creating Memory pool\n" << endl;

    CPUMemoryPool pool(1048576);
    CUDAMemoryPool pool_GPU(1048576);
    Info << "Pool occupancy: " << pool.occupancy() << nl;
    bool dumpFields = false;

    int N = 16;

    // Test CPU memory pool
    Info << "\nAllocating field " << "Test_1" << " (2.5 to 4.0):" << nl;
    scalar* Test_1_ptr = pool.push<scalar>("Test_1", N);
    for (int ii = 0; ii < N; ii++) Test_1_ptr[ii] = ((double) ii) * (1.0 / (((double) N) - 1.0)) * 1.5 + 2.5;
    Info << "\nAllocating field " << "Test_2" << " = Test_1:" << nl;
    scalar* Test_2_ptr = pool.push<scalar>("Test_2", N, pool.ptr<scalar>("Test_1"));
    for (int ii = 0; ii < N; ii++) printf("\t%s[%3d] = %23.16f\n", "Test_2", ii, Test_2_ptr[ii]);
    Info << "\nAllocating field " << "Test_3" << " (-100.0 to 13.0)" << nl;
    scalar* Test_3s_ptr = pool.push<scalar>("Test_3", N);
    for (int ii = 0; ii < N; ii++) Test_3s_ptr[ii] = ((double) ii) * (1.0 / (((double) N) - 1.0)) * 113.0 -100.0;
    Info << "\nCopying " << "Test_3" << " into " << "Test_1" << nl;
    pool.copyIn("Test_1", pool.ptr<scalar>("Test_3"));
    for (int ii = 0; ii < N; ii++) printf("\t%s[%3d] = %23.16f\n", "Test_1", ii, Test_1_ptr[ii]);
    Info << "\nCopying " << "Test_1" << " into " << "Test_2" << nl;
    pool.copyOut("Test_1", pool.ptr<scalar>("Test_2"));
    for (int ii = 0; ii < N; ii++) printf("\t%s[%3d] = %23.16f\n", "Test_2", ii, Test_2_ptr[ii]);
    Info << "Reinitializing Test_1 (99.0 to 179.0):" << nl;
    for (int ii = 0; ii < N; ii++) Test_1_ptr[ii] = ((double) ii) * (1.0 / (((double) N) - 1.0)) * 80.0 + 99.0;

    // Test GPU memory pool
    Info << "\nAllocating field " << "Test_1_GPU" << " = Test_1:" << nl;
    scalar* Test_1_GPU_ptr = pool_GPU.push<scalar>("Test_1_GPU", N,  pool.ptr<scalar>("Test_1"));
    Info << "\nCopying " << "Test_1_GPU" << " into " << "Test_2" << nl;
    pool_GPU.copyOut<scalar>("Test_1_GPU", pool.ptr<scalar>("Test_2"));
    for (int ii = 0; ii < N; ii++) printf("\t%s[%3d] = %23.16f\n", "Test_2", ii, Test_2_ptr[ii]);
    Info << "\nAllocating field " << "Test_2_GPU" << nl;
    scalar* Test_2_GPU_ptr = pool_GPU.push<scalar>("Test_2_GPU", N);
    Info << "\nCopying " << "Test_3" << " into " << "Test_2_GPU" << nl;
    pool_GPU.copyIn<scalar>("Test_2_GPU", pool.ptr<scalar>("Test_3"));
    Info << "\nCopying " << "Test_2_GPU" << " into " << "Test_2" << nl;
    pool_GPU.copyOut<scalar>("Test_2_GPU", pool.ptr<scalar>("Test_2"));
    for (int ii = 0; ii < N; ii++) printf("\t%s[%3d] = %23.16f\n", "Test_2", ii, Test_2_ptr[ii]);

    Info << "\nAdding " << "Test_1_GPU" << " and " << "Test_2_GPU" << nl;
    add_wrapper(N, Test_1_GPU_ptr, Test_2_GPU_ptr);
    Info << "\nCopying " << "Test_1_GPU+Test_2_GPU" << " into " << "Test_2" << nl;
    pool_GPU.copyOut<scalar>("Test_2_GPU", pool.ptr<scalar>("Test_2"));
    for (int ii = 0; ii < N; ii++) printf("\t%s[%3d] = %23.16f\n", "Test_2", ii, Test_2_ptr[ii]);

    /*
    Info << "\nAllocating field " << "CellCenters" << " (2.5 to 4.0):" << nl;
    scalar* cellCentres_ptr = pool.push<scalar>("CellCenters", 1024);
    Info << "\tAdding 1024 scalars brings total bytes to: " << pool.allocatedSize() << nl;
    printf("\tAllocated at address: %llu - %llu (check)\n", (unsigned long long) cellCentres_ptr, (unsigned long long) pool.ptr<scalar>("CellCenters"));
    Info << "\tPool occupancy: " << pool.occupancy() << nl;
    for (int ii = 0; ii < 1024; ii++) cellCentres_ptr[ii] = ((double) ii) * 0.000977517106549364614 * 1.5 + 2.5;

    Info << "\nAllocating field " << "FaceCenters" << "(1.0 to 4.5):" << nl;
    double* FaceCenters_ptr = pool.push<double>("FaceCenters", 1024);
    Info << "\tAdding 1024 doubles brings total bytes to: " << pool.allocatedSize() << nl;
    printf("\tAllocated at address: %llu - %llu (check)\n", (unsigned long long) FaceCenters_ptr, (unsigned long long) pool.ptr<double>("FaceCenters"));
    Info << "\tPool occupancy: " << pool.occupancy() << nl;
    for (int ii = 0; ii < 1024; ii++) FaceCenters_ptr[ii] = ((double) ii) * 0.000977517106549364614 * 3.5 + 1;

    Info << "\nAllocating field " << "U" << ":" << nl;
    char* U_ptr = pool.push<char>("U", 1024);
    Info << "\tAdding 1024 chars brings total bytes to: " << pool.allocatedSize() << nl;
    printf("\tAllocated at address: %llu - %llu (check)\n", (unsigned long long) U_ptr, (unsigned long long) pool.ptr<char>("U"));
    Info << "\tPool occupancy: " << pool.occupancy() << nl;
    for (int ii = 0; ii < 1024; ii++) U_ptr[ii] = (char) ((ii % 26) + 65);

    Info << "\nAllocating field " << "p" << "(2048 to 4094):" << nl;
    label* p_ptr = pool.push<label>("p", 1024);
    Info << "\tAdding 1024 labels brings total bytes to: " << pool.allocatedSize() << nl;
    printf("\tAllocated at address: %llu - %llu (check)\n", (unsigned long long) p_ptr, (unsigned long long) pool.ptr<label>("p"));
    Info << "\tPool occupancy: " << pool.occupancy() << nl;
    for (int ii = 0; ii < 1024; ii++) p_ptr[ii] = 2048 + 2 * ii;

    if (dumpFields)
    {
        printf("\nContents of field %s:\n", "U");
        for (int ii = 0; ii < 1024; ii++) printf("\t%12s[%4d] = %c\n", "U", ii, U_ptr[ii]);
        printf("\nContents of field %s:\n", "p");
        for (int ii = 0; ii < 1024; ii++) printf("\t%12s[%4d] = %d\n", "p", ii, p_ptr[ii]);
    }

    Info << "\nDeallocating field " << "p" << ":" << nl;
    pool.pop("p");
    Info << "\tRemoving last field brings total bytes to: " << pool.allocatedSize() << nl;
    Info << "\tPool occupancy: " << pool.occupancy() << nl;

    Info << "\nDeallocating field " << "U" << ":" << nl;
    pool.pop("U");
    Info << "\tRemoving last field brings total bytes to: " << pool.allocatedSize() << nl;
    Info << "\tPool occupancy: " << pool.occupancy() << nl;

    Info << "\nAllocating field " << "grad" << "(-5.0 to 5.0):" << nl;
    scalar* grad_ptr = pool.push<scalar>("grad", 1024);
    Info << "\tAdding 1024 scalars brings total bytes to: " << pool.allocatedSize() << nl;
    printf("\tAllocated at address: %llu - %llu (check)\n", (unsigned long long) grad_ptr, (unsigned long long) pool.ptr<scalar>("grad"));
    Info << "\tPool occupancy: " << pool.occupancy() << nl;
    for (int ii = 0; ii < 1024; ii++) grad_ptr[ii] = ((double) ii) * 0.000977517106549364614 * 10.0 + -5.0;

    if (dumpFields)
    {
        printf("\nContents of field %s:\n", "CellCenters");
        for (int ii = 0; ii < 1024; ii++) printf("\t%12s[%4d] = %23.16f\n", "CellCenters", ii, cellCentres_ptr[ii]);
        printf("\nContents of field %s:\n", "FaceCenters");
        for (int ii = 0; ii < 1024; ii++) printf("\t%12s[%4d] = %23.16f\n", "FaceCenters", ii, FaceCenters_ptr[ii]);
        printf("\nContents of field %s:\n", "grad");
        for (int ii = 0; ii < 1024; ii++) printf("\t%12s[%4d] = %23.16f\n", "grad", ii, grad_ptr[ii]);
    }

    scalar* gradGPU_ptr =  pool_GPU.push<scalar>("grad", 1024, grad_ptr);
    Info << "\tAdding 1024 scalars brings total bytes on GPU to: " << pool_GPU.allocatedSize() << nl;
    printf("\tAllocated at address: %llu - %llu (check)\n", (unsigned long long) gradGPU_ptr, (unsigned long long) pool_GPU.ptr<scalar>("grad"));
    Info << "\tPool occupancy: " << pool_GPU.occupancy() << nl;
    */
/*
    gpuField Ugpu;
    Ugpu.copy(Ucpu);
    gpuField p;
    gpuVectorMatrix Ueqn;
    gpuScalarMatrix peqn;
*/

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

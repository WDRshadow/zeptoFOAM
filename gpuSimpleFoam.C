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
    Info << "Internal edges using 0,1 or 2 boundary points. " << mesh.nInternalEdges() << nl << nl;
    mesh.printAllocated();

    // const vectorField& cellCentres() const;
    vector* cCentres_ptr =  (vector*) mesh.cellCentres().cdata();

    // const vectorField& faceCentres() const;
    vector* fCentres_ptr =  (vector*) mesh.faceCentres().cdata();

    // const scalarField& cellVolumes() const;
    scalar* cVolumes_ptr =  (scalar*) mesh.cellVolumes().cdata();

    // const vectorField& faceAreas() const;
    vector* fAreaVec_ptr =  (vector*) mesh.faceAreas().cdata();

    // const labelUList& owner() const
    label* owners_ptr = (label*) mesh.owner().cdata();

    // const labelUList& neighbour() const
    label* neighs_ptr = (label*) mesh.neighbour().cdata();

    // Push fSrfArea_ to memory pool:
    scalar* fSrfArea_ptr = (scalar*) mesh.magSf().cdata();

    printf("\nCheck face areas pointers: %llu - %llu\n\n", (unsigned long long) mesh.Sf().cdata(), (unsigned long long) mesh.faceAreas().cdata());

    Info << "# ============================================================================================ #" << nl;
    Info << "import numpy as np" << nl;
    Info << "import matplotlib.pyplot as plt" << nl;
    Info << "nCells=" << mesh.nCells() << nl;
    Info << "nFaces=" << mesh.nFaces() << nl;
    Info << "nInternalFaces=" << mesh.nInternalFaces() << nl;
    Info << "cCentres_ptr=np.zeros((nCells,3), dtype=np.float64)" << nl;
    Info << "cVolumes_ptr=np.zeros((nCells,1), dtype=np.float64)" << nl;
    Info << "fCentres_ptr=np.zeros((nFaces,3), dtype=np.float64)" << nl;
    Info << "fAreaVec_ptr=np.zeros((nFaces,3), dtype=np.float64)" << nl;
    Info << "fSrfArea_ptr=np.zeros((nCells,1), dtype=np.float64)" << nl;
    Info << "owners_ptr=np.zeros((nFaces,1), dtype=np.int32)" << nl;
    Info << "neighs_ptr=np.zeros((nInternalFaces,1), dtype=np.int32)" << nl;

    Info << "\n# ============================================================================================ #" << nl;
    Info << "# Dump cell centre coordinates:" << nl;
    for (int ii = 0; ii < mesh.nCells(); ii++) Info << "cCentres_ptr[" << ii << "]=[" << cCentres_ptr[ii][0] << "," << cCentres_ptr[ii][1] << "," << cCentres_ptr[ii][2] << "]" << nl;

    Info << "\n# ============================================================================================ #" << nl;
    Info << "# Dump cell volumes:" << nl;
    for (int ii = 0; ii < mesh.nCells(); ii++) Info << "cVolumes_ptr[" << ii << "]=" <<  cVolumes_ptr[ii] << nl;

    Info << "\n# ============================================================================================ #" << nl;
    Info << "# Dump face centre coordinates (internal):" << nl;
    for (int ii = 0; ii < mesh.nInternalFaces(); ii++) Info << "fCentres_ptr[" << ii << "]=[" <<  fCentres_ptr[ii][0] << "," << fCentres_ptr[ii][1] << "," << fCentres_ptr[ii][2] << "]" << nl;

    Info << "\n# ============================================================================================ #" << nl;
    Info << "# Dump face centre coordinates (boundary):" << nl;
    for (int ii = mesh.nInternalFaces()+1; ii < mesh.nFaces(); ii++) Info << "fCentres_ptr[" << ii << "]=[" <<  fCentres_ptr[ii][0] << "," << fCentres_ptr[ii][1] << "," << fCentres_ptr[ii][2] << "]" << nl;

    Info << "\n# ============================================================================================ #" << nl;
    Info << "# Dump face area vectors (internal):" << nl;
    for (int ii = 0; ii < mesh.nInternalFaces(); ii++) Info << "fAreaVec_ptr[" << ii << "]=[" <<  fAreaVec_ptr[ii][0] << "," << fAreaVec_ptr[ii][1] << "," << fAreaVec_ptr[ii][2] << "]" << nl;

    Info << "\n# ============================================================================================ #" << nl;
    Info << "# Dump face area vectors (boundary):" << nl;
    for (int ii = mesh.nInternalFaces()+1; ii < mesh.nFaces(); ii++) Info << "fAreaVec_ptr[" << ii << "]=[" <<  fAreaVec_ptr[ii][0] << "," << fAreaVec_ptr[ii][1] << "," << fAreaVec_ptr[ii][2] << "]" << nl;

    Info << "\n# ============================================================================================ #" << nl;
    Info << "# Dump Areas (internal):" << nl;
    for (int ii = 0; ii < mesh.nInternalFaces(); ii++) Info << "fSrfArea_ptr[" << ii << "]=" <<  fSrfArea_ptr[ii] << nl;

    Info << "\n# ============================================================================================ #" << nl;
    Info << "# Dump owner list (internal):" << nl;
    for (int ii = 0; ii < mesh.nInternalFaces(); ii++) Info << "owners_ptr[" << ii << "]=" <<  owners_ptr[ii] << nl;

    Info << "\n# ============================================================================================ #" << nl;
    Info << "# Dump owner list (boundary):" << nl;
    for (int ii = mesh.nInternalFaces()+1; ii < mesh.nFaces(); ii++) Info << "owners_ptr[" << ii << "]=" <<  owners_ptr[ii] << nl;

    Info << "\n# ============================================================================================ #" << nl;
    Info << "# Dump neighbour list (internal):" << nl;
    for (int ii = 0; ii < mesh.nInternalFaces(); ii++) Info << "neighs_ptr[" << ii << "]=" <<  neighs_ptr[ii] << nl;

    Info << "# ============================================================================================ #" << nl;

    Info << "Creating Memory pool\n" << nl;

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
    scalar* Test_3_ptr = pool.push<scalar>("Test_3", N);
    for (int ii = 0; ii < N; ii++) Test_3_ptr[ii] = ((double) ii) * (1.0 / (((double) N) - 1.0)) * 113.0 -100.0;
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

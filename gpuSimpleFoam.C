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
#include "cpuMemoryPool.H"
// #include "deviceBoundaryMesh.H"
#ifdef have_cuda
#include "cudaMemoryPool.H"
#endif
#include "deviceFvMatrix.H"
#include "deviceFvMatricesFwd.H"
#include "devicefvm.H"

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

#ifdef have_cuda
    typedef cudaMemoryPool deviceMemoryPool;
    // template <class T> using deviceField = cudaField<T>;
    #define deviceField cudaField
#else
    typedef cpuMemoryPool deviceMemoryPool;
    // template <class T> using deviceField = cpuField<T>;
    #define deviceField cpuField
#endif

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

    // Compute memory pool required size
    uint64 bytesRequired = 0;
    bytesRequired += deviceMeshSize( mesh );
    bytesRequired += deviceVolumeFieldSize <scalar>( mesh ); // Pressure
    bytesRequired += deviceVolumeFieldSize <vector>( mesh ); // Velocity
    bytesRequired += deviceSurfaceFieldSize<scalar>( mesh ); // phi
    bytesRequired += deviceVolumeFieldSize <scalar>( mesh ); // nu
    bytesRequired += deviceSurfaceFieldSize<scalar>( mesh ); // temp (matrix construction)
    bytesRequired += deviceSurfaceFieldSize<scalar>( mesh ); // temp (matrix construction)

    Info << "Creating device memory pool" << nl << nl;
    deviceMemoryPool* device_pool = deviceMemoryPool::getInstance(bytesRequired);

    Info << "device Pool occupancy: " << device_pool->occupancy() << nl << nl;

    Info << "Copying mesh..." << nl << nl;
    deviceMesh<deviceField> GPUMesh( mesh );

    scalar* tmpBuffer = new scalar[GPUMesh.nInternalFaces()];
    GPUMesh.cellCentreDist().copyOut(tmpBuffer, GPUMesh.nInternalFaces());
    for (int ii = 0; ii < GPUMesh.nInternalFaces(); ii++)
        printf("cellCentreDist[%d] = %23.16e\n", ii, tmpBuffer[ii]);
    GPUMesh.ownerFaceDist().copyOut(tmpBuffer, GPUMesh.nInternalFaces());
    for (int ii = 0; ii < GPUMesh.nInternalFaces(); ii++)
        printf("ownerFaceDist[%d] = %23.16e\n", ii, tmpBuffer[ii]);
    GPUMesh.neighFaceDist().copyOut(tmpBuffer, GPUMesh.nInternalFaces());
    for (int ii = 0; ii < GPUMesh.nInternalFaces(); ii++)
        printf("neighFaceDist[%d] = %23.16e\n", ii, tmpBuffer[ii]);
    GPUMesh.interpCoeffs().copyOut(tmpBuffer, GPUMesh.nInternalFaces());
    for (int ii = 0; ii < GPUMesh.nInternalFaces(); ii++)
        printf("interpCoeffs[%d] = %23.16e\n", ii, tmpBuffer[ii]);
    delete [] tmpBuffer;

    Info << "device Pool occupancy: " << device_pool->occupancy() << nl << nl;

    Info << "Copying Pressure field..." << nl << nl;
    deviceVolumeField<deviceField, scalar> GPU_p( "p", GPUMesh, p );

    Info << "Copying Velocity field..." << nl << nl;
    deviceVolumeField<deviceField, vector> GPU_U( "U", GPUMesh, U );

    Info << "Copying Dynamic Viscosity field..." << nl << nl;
    deviceVolumeField<deviceField, scalar> GPU_nu( "nu", GPUMesh, viscosity);

    Info << "Copying phi field..." << nl << nl;
    deviceSurfaceField<deviceField, scalar> GPU_phi( "phi", GPUMesh, phi );

    Info<< "\nStarting time loop\n" << endl;

    while (simple.loop())
    {
        Info<< "Time = " << runTime.timeName() << nl << endl;

        deviceFvMatrix<deviceField, scalar> TEqn
        (
          //   fvm::ddt(T) -
            devicefvm::laplacian<scalar, scalar, deviceField>(GPU_nu, GPU_p)
      // ==
      //   fvOptions(T)
        );

        runTime.write();

        runTime.printExecutionTime(Info);
    }

    Info << "End\n" << endl;

    return 0;
}

// ************************************************************************* //

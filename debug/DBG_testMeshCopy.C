
// Testing the copy of mesh data
bool testCopy   = true;
bool dumpFields = false;

if (testCopy)
{

    // cpu memory pool fields for testing the copies
    // cCentres
    Info << "Allocating field \"" << Foam::cellCentres_n << "\" array (initialized as 0.0)" << nl;
    vector* Test_cellCentres_ptr = pool.push<vector>(Foam::cellCentres_n, mesh.nCells());
    for (int ii = 1; ii < mesh.nCells(); ii++) Test_cellCentres_ptr[ii] = {0.0, 0.0, 0.0};
    // cVolumes
    Info << "Allocating field \"" << Foam::cellVolumes_n << "\" array (initialized as 0.0)" << nl;
    scalar* Test_cellVolumes_ptr = pool.push<scalar>(Foam::cellVolumes_n, mesh.nCells());
    for (int ii = 1; ii < mesh.nCells(); ii++) Test_cellVolumes_ptr[ii] = 0.0;
    // fAreaVec
    Info << "Allocating field \"" << Foam::faceAreaVectors_n << "\" array (initialized as 0.0)" << nl;
    vector* Test_faceAreaVectors_ptr = pool.push<vector>(Foam::faceAreaVectors_n, mesh.nFaces());
    for (int ii = 1; ii < mesh.nFaces(); ii++) Test_faceAreaVectors_ptr[ii] = {0.0, 0.0, 0.0};
    // fCentres
    Info << "Allocating field \"" << Foam::faceCentres_n << "\" array (initialized as 0.0)" << nl;
    vector* Test_faceCentres_ptr = pool.push<vector>(Foam::faceCentres_n, mesh.nFaces());
    for (int ii = 1; ii < mesh.nFaces(); ii++) Test_faceCentres_ptr[ii] = {0.0, 0.0, 0.0};
    // owners
    Info << "Allocating field \"" << Foam::owners_n << "\" array (initialized as 0)" << nl;
    label* Test_owners_ptr = pool.push<label>(Foam::owners_n, mesh.nFaces());
    for (int ii = 1; ii < mesh.nFaces(); ii++) Test_owners_ptr[ii] = 0;
    // neighs
    Info << "Allocating field \"" << Foam::neighs_n << "\" array (initialized as 0)" << nl << nl;
    label* Test_neighs_ptr = pool.push<label>(Foam::neighs_n, mesh.nInternalFaces());
    for (int ii = 1; ii < mesh.nInternalFaces(); ii++) Test_neighs_ptr[ii] = 0;

    Info << "       Pool occupancy: " << pool.occupancy()     << nl;
    Info << "device Pool occupancy: " << pool_GPU.occupancy() << nl << nl;

    // Checking addressing works
    uint64 addrErr = 0;
    addrErr += abs(Test_cellCentres_ptr - pool.ptr<vector>(Foam::cellCentres_n));
    addrErr += abs(Test_cellVolumes_ptr - pool.ptr<scalar>(Foam::cellVolumes_n));
    addrErr += abs(Test_faceAreaVectors_ptr - pool.ptr<vector>(Foam::faceAreaVectors_n));
    addrErr += abs(Test_faceCentres_ptr - pool.ptr<vector>(Foam::faceCentres_n));
    addrErr += abs(Test_owners_ptr   - pool.ptr<label> (Foam::owners_n  ));
    addrErr += abs(Test_neighs_ptr   - pool.ptr<label> (Foam::neighs_n  ));
    printf("Total addressing error: %llu\n\n", addrErr);

    // Copying mesh data from GPU memory pool to cpu memory pool
    Info << "Copying \"" << Foam::cellCentres_n << "\" array from GPU to host" << nl;
    pool_GPU.copyOut<vector>(Foam::cellCentres_n, pool.ptr<vector>(Foam::cellCentres_n));
    Info << "Copying \"" << Foam::cellVolumes_n << "\" array from GPU to host" << nl;
    pool_GPU.copyOut<scalar>(Foam::cellVolumes_n, pool.ptr<scalar>(Foam::cellVolumes_n));
    Info << "Copying \"" << Foam::faceAreaVectors_n << "\" array from GPU to host" << nl;
    pool_GPU.copyOut<vector>(Foam::faceAreaVectors_n, pool.ptr<vector>(Foam::faceAreaVectors_n));
    Info << "Copying \"" << Foam::faceCentres_n << "\" array from GPU to host" << nl;
    pool_GPU.copyOut<vector>(Foam::faceCentres_n, pool.ptr<vector>(Foam::faceCentres_n));
    Info << "Copying \"" << Foam::owners_n   << "\" array from GPU to host" << nl;
    pool_GPU.copyOut<label>(Foam::owners_n,    pool.ptr<label> (Foam::owners_n));
    Info << "Copying \"" << Foam::neighs_n   << "\" array from GPU to host" << nl;
    pool_GPU.copyOut<label>(Foam::neighs_n,    pool.ptr<label> (Foam::neighs_n));

    if (dumpFields)
    {
        // Dump cell centre coordinates
        Info << nl << "# ============================================================================================ #" << nl;
        Info << "Mesh cell centre coordinates:" << nl;
        vector x = {0., 0., 0.005};
        scalar err;
        for (int ii = 0; ii < mesh.nCells(); ii++)
        {
            x[0] = 0.0025 + 0.005 * ((double) (ii % 20));
            x[1] = 0.0025 + 0.005 * ((double) (ii / 20));
            err += (((x[0] - Test_cellCentres_ptr[ii][0]) * (x[0] - Test_cellCentres_ptr[ii][0])) +
                    ((x[1] - Test_cellCentres_ptr[ii][1]) * (x[1] - Test_cellCentres_ptr[ii][1])) +
                    ((x[2] - Test_cellCentres_ptr[ii][2]) * (x[2] - Test_cellCentres_ptr[ii][2])));
            Info << "\t" << Foam::cellCentres_n;
            printf(" [%3d] = [%23.16f, %23.16f, %23.16f]\n", ii, Test_cellCentres_ptr[ii][0], Test_cellCentres_ptr[ii][1], Test_cellCentres_ptr[ii][2]);
        }
        printf("\nTotal error: %23.16e\n", err);

        // Dump cell volumes
        Info << nl << "# ============================================================================================ #" << nl;
        Info << "Mesh cell volumes:" << nl;
        for (int ii = 0; ii < mesh.nCells(); ii++)
        {
            Info << "\t" << Foam::cellVolumes_n;
            printf(" [%3d] = %23.16f\n", ii, Test_cellVolumes_ptr[ii]);
        }
        printf("\nTotal error: %23.16e\n\n", err);

        // Dump face centre coordinates
        Info << nl << "# ============================================================================================ #" << nl;
        Info << "Mesh face centre coordinates (internal):" << nl;
        for (int ii = 0; ii < mesh.nInternalFaces(); ii++)
        {
            Info << "\t" << Foam::faceCentres_n;
            printf(" [%3d] = [%23.16f, %23.16f, %23.16f]\n", ii, Test_faceCentres_ptr[ii][0], Test_faceCentres_ptr[ii][1], Test_faceCentres_ptr[ii][2]);
        }
        Info << nl << "Mesh face centre coordinates (boundary):" << nl;
        for (int ii = mesh.nInternalFaces() + 1; ii < mesh.nFaces(); ii++)
        {
            Info << "\t" << Foam::faceCentres_n;
            printf(" [%3d] = [%23.16f, %23.16f, %23.16f]\n", ii, Test_faceCentres_ptr[ii][0], Test_faceCentres_ptr[ii][1], Test_faceCentres_ptr[ii][2]);
        }

        // Dump face area vectors
        Info << nl << "# ============================================================================================ #" << nl;
        Info << "Mesh face area vectors (internal):" << nl;
        for (int ii = 0; ii < mesh.nInternalFaces(); ii++)
        {
            Info << "\t" << Foam::faceAreaVectors_n;
            printf(" [%3d] = [%23.16f, %23.16f, %23.16f]\n", ii, Test_faceAreaVectors_ptr[ii][0], Test_faceAreaVectors_ptr[ii][1], Test_faceAreaVectors_ptr[ii][2]);
        }
        Info << nl << "Mesh face area vectors (boundary):" << nl;
        for (int ii = mesh.nInternalFaces() + 1; ii < mesh.nFaces(); ii++)
        {
            Info << "\t" << Foam::faceAreaVectors_n;
            printf(" [%3d] = [%23.16f, %23.16f, %23.16f]\n", ii, Test_faceAreaVectors_ptr[ii][0], Test_faceAreaVectors_ptr[ii][1], Test_faceAreaVectors_ptr[ii][2]);
        }

        // Dump owners list
        Info << nl << "# ============================================================================================ #" << nl;
        Info << "Mesh owners list (internal):" << nl;
        for (int ii = 0; ii < mesh.nInternalFaces(); ii++)
        {
            Info << "\t" << Foam::owners_n;
            printf(" [%3d] = %d\n", ii, Test_owners_ptr[ii]);
        }
        Info << nl << "Mesh owners list (boundary):" << nl;
        for (int ii = mesh.nInternalFaces() + 1; ii < mesh.nFaces(); ii++)
        {
            Info << "\t" << Foam::owners_n;
            printf(" [%3d] = %d\n", ii, Test_owners_ptr[ii]);
        }

        // Dump neighbours list
        Info << nl << "# ============================================================================================ #" << nl;
        Info << "Mesh neighbour list:" << nl;
        for (int ii = 0; ii < mesh.nInternalFaces(); ii++)
        {
            Info << "\t" << Foam::neighs_n;
            printf(" [%3d] = %d\n", ii, Test_neighs_ptr[ii]);
        }

    }

    Info << nl << nl;

}

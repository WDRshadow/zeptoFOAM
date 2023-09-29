
// Testing the copy of mesh data
bool testCopy   = true;
bool dumpFields = false;

if (testCopy)
{

    // CPU memory pool fields for testing the copies
    // cCentres
    Info << "Allocating field \"" << Foam::cCentres_n << "\" array (initialized as 0.0)" << nl;
    vector* Test_cCentres_ptr = pool.push<vector>(Foam::cCentres_n, mesh.nCells());
    for (int ii = 1; ii < mesh.nCells(); ii++) Test_cCentres_ptr[ii] = {0.0, 0.0, 0.0};
    // cVolumes
    Info << "Allocating field \"" << Foam::cVolumes_n << "\" array (initialized as 0.0)" << nl;
    scalar* Test_cVolumes_ptr = pool.push<scalar>(Foam::cVolumes_n, mesh.nCells());
    for (int ii = 1; ii < mesh.nCells(); ii++) Test_cVolumes_ptr[ii] = 0.0;
    // fAreaVec
    Info << "Allocating field \"" << Foam::fAreaVec_n << "\" array (initialized as 0.0)" << nl;
    vector* Test_fAreaVec_ptr = pool.push<vector>(Foam::fAreaVec_n, mesh.nFaces());
    for (int ii = 1; ii < mesh.nFaces(); ii++) Test_fAreaVec_ptr[ii] = {0.0, 0.0, 0.0};
    // fCentres
    Info << "Allocating field \"" << Foam::fCentres_n << "\" array (initialized as 0.0)" << nl;
    vector* Test_fCentres_ptr = pool.push<vector>(Foam::fCentres_n, mesh.nFaces());
    for (int ii = 1; ii < mesh.nFaces(); ii++) Test_fCentres_ptr[ii] = {0.0, 0.0, 0.0};
    // owners
    Info << "Allocating field \"" << Foam::owners_n << "\" array (initialized as 0)" << nl;
    label* Test_owners_ptr = pool.push<label>(Foam::owners_n, mesh.nFaces());
    for (int ii = 1; ii < mesh.nFaces(); ii++) Test_owners_ptr[ii] = 0;
    // neighs
    Info << "Allocating field \"" << Foam::neighs_n << "\" array (initialized as 0)" << nl << nl;
    label* Test_neighs_ptr = pool.push<label>(Foam::neighs_n, mesh.nInternalFaces());
    for (int ii = 1; ii < mesh.nInternalFaces(); ii++) Test_neighs_ptr[ii] = 0;

    Info << "       Pool occupancy: " << pool.occupancy()     << nl;
    Info << "Device Pool occupancy: " << pool_GPU.occupancy() << nl << nl;

    // Checking addressing works
    uint64 addrErr = 0;
    addrErr += abs(Test_cCentres_ptr - pool.ptr<vector>(Foam::cCentres_n));
    addrErr += abs(Test_cVolumes_ptr - pool.ptr<scalar>(Foam::cVolumes_n));
    addrErr += abs(Test_fAreaVec_ptr - pool.ptr<vector>(Foam::fAreaVec_n));
    addrErr += abs(Test_fCentres_ptr - pool.ptr<vector>(Foam::fCentres_n));
    addrErr += abs(Test_owners_ptr   - pool.ptr<label> (Foam::owners_n  ));
    addrErr += abs(Test_neighs_ptr   - pool.ptr<label> (Foam::neighs_n  ));
    printf("Total addressing error: %llu\n\n", addrErr);

    // Copying mesh data from GPU memory pool to CPU memory pool
    Info << "Copying \"" << Foam::cCentres_n << "\" array from GPU to host" << nl;
    pool_GPU.copyOut<vector>(Foam::cCentres_n, pool.ptr<vector>(Foam::cCentres_n));
    Info << "Copying \"" << Foam::cVolumes_n << "\" array from GPU to host" << nl;
    pool_GPU.copyOut<scalar>(Foam::cVolumes_n, pool.ptr<scalar>(Foam::cVolumes_n));
    Info << "Copying \"" << Foam::fAreaVec_n << "\" array from GPU to host" << nl;
    pool_GPU.copyOut<vector>(Foam::fAreaVec_n, pool.ptr<vector>(Foam::fAreaVec_n));
    Info << "Copying \"" << Foam::fCentres_n << "\" array from GPU to host" << nl;
    pool_GPU.copyOut<vector>(Foam::fCentres_n, pool.ptr<vector>(Foam::fCentres_n));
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
            err += (((x[0] - Test_cCentres_ptr[ii][0]) * (x[0] - Test_cCentres_ptr[ii][0])) +
                    ((x[1] - Test_cCentres_ptr[ii][1]) * (x[1] - Test_cCentres_ptr[ii][1])) +
                    ((x[2] - Test_cCentres_ptr[ii][2]) * (x[2] - Test_cCentres_ptr[ii][2])));
            Info << "\t" << Foam::cCentres_n;
            printf(" [%3d] = [%23.16f, %23.16f, %23.16f]\n", ii, Test_cCentres_ptr[ii][0], Test_cCentres_ptr[ii][1], Test_cCentres_ptr[ii][2]);
        }
        printf("\nTotal error: %23.16e\n", err);

        // Dump cell volumes
        Info << nl << "# ============================================================================================ #" << nl;
        Info << "Mesh cell volumes:" << nl;
        for (int ii = 0; ii < mesh.nCells(); ii++)
        {
            Info << "\t" << Foam::cVolumes_n;
            printf(" [%3d] = %23.16f\n", ii, Test_cVolumes_ptr[ii]);
        }
        printf("\nTotal error: %23.16e\n\n", err);

        // Dump face centre coordinates
        Info << nl << "# ============================================================================================ #" << nl;
        Info << "Mesh face centre coordinates (internal):" << nl;
        for (int ii = 0; ii < mesh.nInternalFaces(); ii++)
        {
            Info << "\t" << Foam::fCentres_n;
            printf(" [%3d] = [%23.16f, %23.16f, %23.16f]\n", ii, Test_fCentres_ptr[ii][0], Test_fCentres_ptr[ii][1], Test_fCentres_ptr[ii][2]);
        }
        Info << nl << "Mesh face centre coordinates (boundary):" << nl;
        for (int ii = mesh.nInternalFaces() + 1; ii < mesh.nFaces(); ii++)
        {
            Info << "\t" << Foam::fCentres_n;
            printf(" [%3d] = [%23.16f, %23.16f, %23.16f]\n", ii, Test_fCentres_ptr[ii][0], Test_fCentres_ptr[ii][1], Test_fCentres_ptr[ii][2]);
        }

        // Dump face area vectors
        Info << nl << "# ============================================================================================ #" << nl;
        Info << "Mesh face area vectors (internal):" << nl;
        for (int ii = 0; ii < mesh.nInternalFaces(); ii++)
        {
            Info << "\t" << Foam::fAreaVec_n;
            printf(" [%3d] = [%23.16f, %23.16f, %23.16f]\n", ii, Test_fAreaVec_ptr[ii][0], Test_fAreaVec_ptr[ii][1], Test_fAreaVec_ptr[ii][2]);
        }
        Info << nl << "Mesh face area vectors (boundary):" << nl;
        for (int ii = mesh.nInternalFaces() + 1; ii < mesh.nFaces(); ii++)
        {
            Info << "\t" << Foam::fAreaVec_n;
            printf(" [%3d] = [%23.16f, %23.16f, %23.16f]\n", ii, Test_fAreaVec_ptr[ii][0], Test_fAreaVec_ptr[ii][1], Test_fAreaVec_ptr[ii][2]);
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

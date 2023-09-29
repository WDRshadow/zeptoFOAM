
// Testing the copy of field data
testCopy   = true;
dumpFields = false;

if (testCopy)
{

    // CPU memory pool fields for testing the copies
    // p_cellValues
    Info << "Allocating field \"" << GPU_p.cellValuesName() << "\" array (initialized as 0.0)" << nl;
    scalar* Test_p_cellValues_ptr = pool.push<scalar>(GPU_p.cellValuesName(), GPU_p.cellValuesSize());
    for (int ii = 1; ii < GPU_p.cellValuesSize(); ii++) Test_p_cellValues_ptr[ii] = 0.0;
    // U_cellValues
    Info << "Allocating field \"" << GPU_U.cellValuesName() << "\" array (initialized as 0.0)" << nl;
    vector* Test_U_cellValues_ptr = pool.push<vector>(GPU_U.cellValuesName(), GPU_U.cellValuesSize());
    for (int ii = 1; ii < GPU_U.cellValuesSize(); ii++) Test_U_cellValues_ptr[ii] = {0.0, 0.0, 0.0};
    // p_bdryValues
    // Info << "Allocating field \"" << GPU_p.bdryValuesName() << "\" array (initialized as 0.0)" << nl;
    // scalar* Test_p_bdryValues_ptr = pool.push<scalar>(GPU_p.bdryValuesName(), GPU_p.bdryValuesSize());
    // for (int ii = 1; ii < GPU_p.bdryValuesSize(); ii++) Test_p_bdryValues_ptr[ii] = 0.0;
    // U_bdryValues
    // Info << "Allocating field \"" << GPU_U.bdryValuesName() << "\" array (initialized as 0.0)" << nl;
    // vector* Test_U_bdryValues_ptr = pool.push<vector>(GPU_U.bdryValuesName(), GPU_U.bdryValuesSize());
    // for (int ii = 1; ii < GPU_U.bdryValuesSize(); ii++) Test_U_bdryValues_ptr[ii] = {0.0, 0.0, 0.0};
    // phi_faceValues
    Info << "Allocating field \"" << GPU_phi.faceValuesName() << "\" array (initialized as 0.0)" << nl;
    scalar* Test_phi_faceValues_ptr = pool.push<scalar>(GPU_phi.faceValuesName(), GPU_phi.faceValuesSize());
    for (int ii = 1; ii < GPU_phi.faceValuesSize(); ii++) Test_phi_faceValues_ptr[ii] = 0.0;
    // phi_bdryValues
    // Info << "Allocating field \"" << GPU_phi.bdryValuesName() << "\" array (initialized as 0.0)" << nl;
    // scalar* Test_phi_bdryValues_ptr = pool.push<scalar>(GPU_phi.bdryValuesName(), GPU_phi.bdryValuesSize());
    // for (int ii = 1; ii < GPU_phi.bdryValuesSize(); ii++) Test_phi_bdryValues_ptr[ii] = 0.0;


    Info << nl << "       Pool occupancy: " << pool.occupancy()     << nl;
    Info       << "Device Pool occupancy: " << pool_GPU.occupancy() << nl << nl;

    // Checking addressing works
    uint64 addrErr = 0;
    addrErr += abs(Test_p_cellValues_ptr - pool.ptr<scalar>(GPU_p.cellValuesName()));
    addrErr += abs(Test_U_cellValues_ptr - pool.ptr<vector>(GPU_U.cellValuesName()));
    // addrErr += abs(Test_p_bdryValues_ptr - pool.ptr<scalar>(GPU_p.bdryValuesName()));
    // addrErr += abs(Test_U_bdryValues_ptr - pool.ptr<vector>(GPU_U.bdryValuesName()));
    addrErr += abs(Test_phi_faceValues_ptr - pool.ptr<scalar>(GPU_phi.faceValuesName()));
    // addrErr += abs(Test_phi_bdryValues_ptr - pool.ptr<scalar>(GPU_phi.bdryValuesName()));

    printf("Total addressing error: %llu\n\n", addrErr);


    // Copying mesh data from GPU memory pool to CPU memory pool
    Info << "Copying \"" << GPU_p.cellValuesName() << "\" array from GPU to host" << nl;
    pool_GPU.copyOut<scalar>(GPU_p.cellValuesName(), pool.ptr<scalar>(GPU_p.cellValuesName()));
    Info << "Copying \"" << GPU_U.cellValuesName() << "\" array from GPU to host" << nl;
    pool_GPU.copyOut<vector>(GPU_U.cellValuesName(), pool.ptr<vector>(GPU_U.cellValuesName()));
    // Info << "Copying \"" << GPU_p.bdryValuesName() << "\" array from GPU to host" << nl;
    // pool_GPU.copyOut<scalar>(GPU_p.bdryValuesName(), pool.ptr<scalar>(GPU_p.bdryValuesName()));
    // Info << "Copying \"" << GPU_U.bdryValuesName() << "\" array from GPU to host" << nl;
    // pool_GPU.copyOut<vector>(GPU_U.bdryValuesName(), pool.ptr<vector>(GPU_U.bdryValuesName()));
    Info << "Copying \"" << GPU_phi.faceValuesName() << "\" array from GPU to host" << nl;
    pool_GPU.copyOut<scalar>(GPU_phi.faceValuesName(), pool.ptr<scalar>(GPU_phi.faceValuesName()));
    // Info << "Copying \"" << GPU_phi.bdryValuesName() << "\" array from GPU to host" << nl;
    // pool_GPU.copyOut<scalar>(GPU_phi.bdryValuesName(), pool.ptr<scalar>(GPU_phi.bdryValuesName()));

    if (dumpFields)
    {
        // Dump cell data
        Info << nl << "# ============================================================================================ #" << nl;
        Info << "\"" << GPU_p.cellValuesName() << "\" values" << nl;
        for (int ii = 0; ii < GPU_p.cellValuesSize(); ii++)
        {
            Info << "\t" << GPU_p.cellValuesName();
            printf(" [%3d] = [%23.16f]\n", ii, Test_p_cellValues_ptr[ii] );
        }

        // Dump cell data
        Info << nl << "# ============================================================================================ #" << nl;
        Info << "\"" << GPU_U.cellValuesName() << "\" values" << nl << nl;
        for (int ii = 0; ii < GPU_U.cellValuesSize(); ii++)
        {
            Info << "\t" << GPU_U.cellValuesName();
            printf(" [%3d] = [%23.16f, %23.16f, %23.16f]\n", ii, Test_U_cellValues_ptr[ii][0], Test_U_cellValues_ptr[ii][1], Test_U_cellValues_ptr[ii][2] );
        }

        // Dump bdry data
        // Info << nl << "# ============================================================================================ #" << nl;
        // Info << "\"" << GPU_p.bdryValuesName() << "\" values" << nl;
        // for (int ii = 0; ii < GPU_p.bdryValuesSize(); ii++)
        // {
        //     Info << "\t" << GPU_p.bdryValuesName();
        //     printf(" [%3d] = [%23.16f]\n", ii, Test_p_bdryValues_ptr[ii] );
        // }

        // Dump bdry data
        // Info << nl << "# ============================================================================================ #" << nl;
        // Info << "\"" << GPU_U.bdryValuesName() << "\" values" << nl << nl;
        // for (int ii = 0; ii < GPU_U.bdryValuesSize(); ii++)
        // {
        //     Info << "\t" << GPU_U.bdryValuesName();
        //     printf(" [%3d] = [%23.16f, %23.16f, %23.16f]\n", ii, Test_U_bdryValues_ptr[ii][0], Test_U_bdryValues_ptr[ii][1], Test_U_bdryValues_ptr[ii][2] );
        // }

        // Dump face data
        Info << nl << "# ============================================================================================ #" << nl;
        Info << "\"" << GPU_phi.faceValuesName() << "\" values" << nl << nl;
        for (int ii = 0; ii < GPU_phi.faceValuesSize(); ii++)
        {
            Info << "\t" << GPU_phi.faceValuesName();
            printf(" [%3d] = [%23.16f]\n", ii, Test_phi_faceValues_ptr[ii] );
        }

        // Dump bdry data
        // Info << nl << "# ============================================================================================ #" << nl;
        // Info << "\"" << GPU_phi.bdryValuesName() << "\" values" << nl << nl;
        // for (int ii = 0; ii < GPU_phi.bdryValuesSize(); ii++)
        // {
        //     Info << "\t" << GPU_phi.bdryValuesName();
        //     printf(" [%3d] = [%23.16f]\n", ii, Test_phi_bdryValues_ptr[ii] );
        // }

    }

    Info << nl;

}

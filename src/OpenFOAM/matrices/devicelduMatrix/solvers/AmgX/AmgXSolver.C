/*---------------------------------------------------------------------------*\
  =========                 |
  \\      /  F ield         | OpenFOAM: The Open Source CFD Toolbox
   \\    /   O peration     |
    \\  /    A nd           | www.openfoam.com
     \\/     M anipulation  |
-------------------------------------------------------------------------------
    Copyright (C) 2011-2017 OpenFOAM Foundation
    Copyright (C) 2016-2022 OpenCFD Ltd.
    Copyright (C) 2022-2023 Cineca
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

\*---------------------------------------------------------------------------*/

#ifdef have_amgx

#include "AmgXSolver.H"
#include "deviceField.H"
#include "global.cuh"

// initialize AmgXSolver::count to 0
int Foam::AmgXSolver::count = 0;

// initialize AmgXSolver::rsrc to nullptr;
AMGX_resources_handle Foam::AmgXSolver::rsrc = nullptr;


// * * * * * * * * * * * * * * * * Constructors  * * * * * * * * * * * * * * //

/* \implements AmgXSolver::AmgXSolver */
/*Foam::AmgXSolver::AmgXSolver
(
    const MPI_Comm &comm,
    const std::string &modeStr,
    const std::string &cfgFile
)
{
    initialize(comm, modeStr, cfgFile);
}*/

// * * * * * * * * * * * * * * * Destructor * * * * * * * * * * * * * * * * * //

/* \implements AmgXSolver::~AmgXSolver */
Foam::AmgXSolver::~AmgXSolver()
{
    if (isInitialised)
        finalize();
}

// * * * * * * * * * * * * * * * Utilities * * * * * * * * * * * * * * * * * * //

void checkAmgXerror(AMGX_RC code, Foam::word function)
{
    char buff[256];
    AMGX_get_error_string(code, buff, 256);
    if(code != AMGX_RC_OK){
        AMGX_get_error_string(code, buff, 256);
        Foam::Info << function << "returned: " << buff << Foam::nl;
    }
}

// * * * * * * * * * * * * * * Member functions  * * * * * * * * * * * * * * * //

/* \implements AmgXSolver::initialize*/
template<template<class> class deviceField>
void Foam::AmgXSolver<deviceField>::initialize(
    const word &modeStr,
    const string &configStr //fileName &cfgFile
)
{
    // increase the number of AmgXSolver instances
    count += 1;

    // get the mode of AmgX solver
    setMode(modeStr); //CHK;

    initAmgX(configStr); //CHK;

    isInitialised = true;
}

/* \implements AmgXSolver::initialize*/
template<template<class> class deviceField>
void Foam::AmgXSolver<deviceField>::initialize(
    const MPI_Comm &comm,
    const word &modeStr,
    const string &configStr //fileName &cfgFile
)
{
    // if this instance has already been initialized, skip
    //if (isInitialised) SETERRQ(PETSC_COMM_SELF, PETSC_ERR_ARG_WRONGSTATE,
    //        "This AmgXSolver instance has been initialized on this process.");

    // increase the number of AmgXSolver instances
    count += 1;

    // get the name of this node
    /*int     len;
    char    name[MPI_MAX_PROCESSOR_NAME];
    ierr = MPI_Get_processor_name(name, &len); CHK;
    nodeName = name;*/

    // get the mode of AmgX solver
    setMode(modeStr); //CHK;

    // initialize communicators and corresponding information
    initMPIcomms(comm); //CHK;

    // only processes in gpuWorld are required to initialize AmgX
    // if (myGpuWorldRank_ == 0)
    // {
    //     initAmgX(configStr); // CHK;
    // }

    initAmgX(configStr); //CHK;

    isInitialised = true;
}

/* \implements AmgXSolver::setMode */
void Foam::AmgXSolver::setMode(const word &modeStr)
{
    if (modeStr == "dDDI")
        mode = AMGX_mode_dDDI;
    else if (modeStr == "dDFI")
        mode = AMGX_mode_dDFI;
    else if (modeStr == "dFFI")
        mode = AMGX_mode_dFFI;
    else // NOTA: non ho usato la funzione SETERRQ perchè non ho capito dove è implementata e non ho MPI in questo caso
        Info << modeStr.c_str() << " is not an available mode! Available modes are: dDDI, dDFI, dFFI." <<  nl;
    /*else if (modeStr[0] == 'h')
        SETERRQ1(MPI_COMM_WORLD, PETSC_ERR_ARG_WRONG,
                "CPU mode, %s, is not supported in this wrapper!",
                modeStr.c_str());
    else
        SETERRQ1(MPI_COMM_WORLD, PETSC_ERR_ARG_WRONG,
                "%s is not an available mode! Available modes are: "
                "dDDI, dDFI, dFFI.\n", modeStr.c_str());*/
}


/* \implements AmgXSolver::initMPIcomms */
template<template<class> class deviceField>
void Foam::AmgXSolver<deviceField>::initMPIcomms(const MPI_Comm &comm)
{
    int ierr;

    //- duplicate the global communicator
    ierr = MPI_Comm_dup(comm, &gpuWorld_);
    ierr = MPI_Comm_set_name(gpuWorld_, "gpuWorld");
    // gpuWorld_ = UPstream::worldComm;

    //- get size and rank for global communicator
    ierr = MPI_Comm_size(gpuWorld_, &gpuWorldSize_);
    ierr = MPI_Comm_rank(gpuWorld_, &myGpuWorldRank_);
    // gpuWorldSize_ = Pstream::nProcs();
    // myGpuWorldRank_ = Pstream::myProcNo();

    cudaGetDeviceCount(&nDevs_);
    devID_ = myGpuWorldRank_;
    printf("---- DeviceID = %d\n", devID_);
    cudaSetDevice(devID_);

    if(myGpuWorldRank_ == 0) Info << "n tasks = " << gpuWorldSize_ << nl;
    Info << "my rank = " << myGpuWorldRank_ << nl;

    ierr = MPI_Barrier(gpuWorld_);
}


/* \implements AmgXSolver::initMPIcomms */
template<template<class> class deviceField>
void Foam::AmgXSolver<deviceField>::initMPIcomms(const MPI_Comm &comm)
{
    int ierr;

    //- duplicate the global communicator
    ierr = MPI_Comm_dup(comm, &gpuWorld_);
    ierr = MPI_Comm_set_name(gpuWorld_, "gpuWorld");

    //- get size and rank for global communicator
    ierr = MPI_Comm_size(gpuWorld_, &gpuWorldSize_);
    ierr = MPI_Comm_rank(gpuWorld_, &myGpuWorldRank_);

    if(myGpuWorldRank_ == 0) Info << "n tasks = " << gpuWorldSize_ << nl;
    Info << "my rank = " << myGpuWorldRank_ << nl;

    ierr = MPI_Barrier(gpuWorld_);
}


/* \implements AmgXSolver::initAmgX */
template<template<class> class deviceField>
void Foam::AmgXSolver<deviceField>::initAmgX(const string &configStr) //fileName &cfgFile)
{
    // only the first instance (AmgX solver) is in charge of initializing AmgX
    if (count == 1)
    {
        // initialize AmgX
        AMGX_SAFE_CALL(AMGX_initialize());

        // intialize AmgX plugings
        AMGX_SAFE_CALL(AMGX_initialize_plugins());

        // only the master process can output something on the screen
        AMGX_SAFE_CALL(AMGX_register_print_callback(
                    [](const char *msg, int length)->void
                    {Info << msg << nl;}));
                    // {petscPrintf(gpuWorld_, "%s", msg);}));

        // let AmgX to handle errors returned
        AMGX_SAFE_CALL(AMGX_install_signal_handler());
    }

    // create an AmgX configure object
    if(configStr.contains("system"))
    {
        AMGX_SAFE_CALL(AMGX_config_create_from_file(&cfg, configStr.c_str())); //.c_str()));
    }
    else
    {
        AMGX_SAFE_CALL(AMGX_config_create(&cfg, configStr.c_str()));
    }

    // let AmgX handle returned error codes internally
    AMGX_SAFE_CALL(AMGX_config_add_parameters(&cfg, "exception_handling=1"));

    // create an AmgX resource object, only the first instance is in charge
    if (count == 1) 
    {
        if (Pstream::nProcs() == 1)
        {
            AMGX_resources_create_simple(&rsrc, cfg);
        }
        else
        {
            AMGX_resources_create(&rsrc, cfg, &gpuWorld_, 1, &myGpuWorldRank_);
        }
    }

    // create AmgX vector object for unknowns and RHS
    AMGX_vector_create(&AmgXP, rsrc, mode);
    AMGX_vector_create(&AmgXRHS, rsrc, mode);

    // create AmgX matrix object for unknowns and RHS
    Info << "---- Sto per creare la matrice" << nl;
    checkAmgXerror(AMGX_matrix_create(&AmgXA, rsrc, mode), "MAtrix creation");

    // create an AmgX solver object
    AMGX_solver_create(&solver, rsrc, mode, cfg);

    // obtain the default number of rings based on current configuration
    AMGX_config_get_default_number_of_rings(cfg, &ring);
}

/* \implements AmgXSolver::finalize */
void Foam::AmgXSolver::finalize()
{
    // skip if this instance has not been initialised
    if (!isInitialised)
    {
        fprintf(stderr,
                "This AmgXWrapper has not been initialised. "
                "Please initialise it before finalization.\n");
        //PetscFunctionReturn(1);
    }

    // only processes using GPU are required to destroy AmgX content
    /*if (gpuProc == 0)
    {*/
    // destroy solver instance
    AMGX_solver_destroy(solver);

    // destroy matrix instance
    AMGX_matrix_destroy(AmgXA);

    // destroy RHS and unknown vectors
    AMGX_vector_destroy(AmgXP);
    AMGX_vector_destroy(AmgXRHS);

    // only the last instance need to destroy resource and finalizing AmgX
    if (count == 1)
    {
        AMGX_resources_destroy(rsrc);
        AMGX_SAFE_CALL(AMGX_config_destroy(cfg));

        AMGX_SAFE_CALL(AMGX_finalize_plugins());
        AMGX_SAFE_CALL(AMGX_finalize());
    }
    else
    {
        AMGX_config_destroy(cfg);
    }

    // destroy gpuWorld
    // MPI_Comm_free(&gpuWorld_);  //CHK;
    // }

    // re-set necessary variables in case users want to reuse
    // the variable of this instance for a new instance
    /*gpuProc = MPI_UNDEFINED;
    ierr = MPI_Comm_free(&globalCpuWorld); CHK;
    ierr = MPI_Comm_free(&localCpuWorld); CHK;
    ierr = MPI_Comm_free(&devWorld); CHK;*/

    // decrease the number of instances
    count -= 1;

    // change status
    isInitialised = false;
}

/* \implements AmgXSolver::setOperator */
void Foam::AmgXSolver::setOperator
(
    const label nLocalRows,
    const label nGlobalRows,
    const label nLocalNz,
    const deviceCsrMatrix& matrix
)
{
    /// Check the matrix size is not larger than tolerated by AmgX
    if(nLocalRows > std::numeric_limits<int>::max())
    {
        fprintf(stderr,
                "AmgX does not support a global number of rows greater than "
                "what can be stored in 32 bits (nGlobalRows = %d).\n",
                nLocalRows);
        // PetscFunctionReturn(1);
    }

    // const int nRows = (matrix.isConsolidated()) ? matrix.getNConsRows() : nLocalRows;
    // const int nNz = (matrix.isConsolidated()) ? matrix.getNConsNz() : nLocalNz;

    if (nLocalNz > std::numeric_limits<int>::max())
    {
        fprintf(stderr,
                "AmgX does not support non-zeros per (consolidated) rank greater than"
                "what can be stored in 32 bits (nLocalNz = %d).\n",
                nLocalNz);
        // PetscFunctionReturn(1);
    }

    const int * ownStart = matrix.ownerStart().cdata();
    const int * colInd = matrix.colIndices().cdata();
    const double * matValDouble = matrix.values().cdata();
    const void * matValues = matrix.values().cdata();

    if(Pstream::nProcs() == 1)
    {
        AMGX_matrix_upload_all(
        AmgXA, nLocalRows, nLocalNz, 1, 1,
        ownStart, colInd, matValues, nullptr);

        // bind the matrix A to the solver
        AMGX_solver_setup(solver, AmgXA);

        // connect (bind) vectors to the matrix
        AMGX_vector_bind(AmgXP, AmgXA);
        AMGX_vector_bind(AmgXRHS, AmgXA);
    }
    else
    {
        int ierr;

        // upload matrix A to AmgX
        // if (gpuWorld_ != MPI_COMM_NULL)
        // {
        printf("---- 1 barrier setOperator");
        ierr = MPI_Barrier(gpuWorld_); // CHK;
        printf("---- passata 1 barrier setOperator");

        AMGX_distribution_handle dist;
        AMGX_distribution_create(&dist, cfg);

        // Must persist until after we call upload
        std::vector<int> offsets(gpuWorldSize_ + 1, 0);

        // Determine the number of rows per GPU
        std::vector<int> nRowsPerGPU(gpuWorldSize_);
        ierr = MPI_Allgather(&nLocalRows, 1, MPI_INT, nRowsPerGPU.data(), 1, MPI_INT, gpuWorld_); // CHK;

        // Calculate the global offsets
        std::partial_sum(nRowsPerGPU.begin(), nRowsPerGPU.end(), offsets.begin() + 1);

        AMGX_distribution_set_partition_data(dist, AMGX_DIST_PARTITION_OFFSETS, offsets.data());

        // Set the column indices size, 32- / 64-bit
        AMGX_distribution_set_32bit_colindices(dist, true);

        AMGX_matrix_upload_distributed(
            AmgXA, nGlobalRows, nLocalRows, nLocalNz, 1, 1, matrix.ownerStart().cdata(),
            matrix.colIndices().cdata(), matrix.values().cdata(), nullptr, dist);

        AMGX_distribution_destroy(dist);

        // bind the matrix A to the solver
        AMGX_solver_setup(solver, AmgXA);

        // connect (bind) vectors to the matrix
        AMGX_vector_bind(AmgXP, AmgXA);
        AMGX_vector_bind(AmgXRHS, AmgXA);

        ierr = MPI_Barrier(gpuWorld_); //CHK;
        // }
    }
}


/* \implements AmgXSolver::updateOperator */
void Foam::AmgXSolver::updateOperator
(
    const label nLocalRows,
    const label nLocalNz,
    const deviceCsrMatrix& matrix
)
{
    const void * matValues = matrix.values().cdata();

    AMGX_matrix_replace_coefficients(AmgXA, nLocalRows, nLocalNz, matValues, nullptr);

    // Re-setup the solver (a reduced overhead setup that accounts for consistent matrix structure)
    AMGX_solver_resetup(solver, AmgXA);

    /*const int nRows = (matrix.isConsolidated()) ? matrix.getNConsRows() : nLocalRows;
    const int nNz = (matrix.isConsolidated()) ? matrix.getNConsNz() : nLocalNz;

    int ierr;
    // Replace the coefficients for the CSR matrix A within AmgX
    if (gpuWorld != MPI_COMM_NULL)
    {
        AMGX_matrix_replace_coefficients(AmgXA, nRows, nNz, matrix.getValues(), nullptr);

        // Re-setup the solver (a reduced overhead setup that accounts for consistent matrix structure)
        AMGX_solver_resetup(solver, AmgXA);
    }

    ierr = MPI_Barrier(globalCpuWorld); CHK;
    */
}

/* \implements AmgXSolver::solve */
void Foam::AmgXSolver::solve
(
    const label nLocalRows,
    scalar* pscalar,
    const scalar* bscalar
    // const deviceCsrMatrix& matrix
)
{
    // Upload vectors to AmgX
    AMGX_vector_upload(AmgXP, nLocalRows, 1, pscalar);
    AMGX_vector_upload(AmgXRHS, nLocalRows, 1, bscalar);

    // Solve
    AMGX_solver_solve(solver, AmgXRHS, AmgXP);

    // Get the status of the solver
    AMGX_SOLVE_STATUS status;
    AMGX_solver_get_status(solver, &status);

    // Check whether the solver successfully solved the problem
    if (status != AMGX_SOLVE_SUCCESS)
    {
        fprintf(stderr, "AmgX solver failed to solve the system! "
                        "The error code is %d.\n",
                status);
    }

    // Download data from device
    AMGX_vector_download(AmgXP, pscalar);

    /*PetscScalar* p;
    PetscScalar* b;
    PetscInt nRows;

    PetscInt ierr;
    if (matrix.isConsolidated())
    {
        p = matrix.getPCons();
        b = matrix.getRHSCons();

        const int* rowDispls = matrix.getRowDispls();
        CHECK(cudaMemcpy((void **)&p[rowDispls[myDevWorldRank]], pscalar, sizeof(PetscScalar) * nLocalRows, cudaMemcpyDefault));
        CHECK(cudaMemcpy((void **)&b[rowDispls[myDevWorldRank]], bscalar, sizeof(PetscScalar) * nLocalRows, cudaMemcpyDefault));

        // Override the number of rows as the consolidated number of rows
        nRows = matrix.getNConsRows();

        // Sync as cudaMemcpy to IPC buffers so device to device copies, which are non-blocking w.r.t host
        // All ranks in devWorld have the same value for isConsolidated
        CHECK(cudaDeviceSynchronize());
        ierr = MPI_Barrier(devWorld); CHK;
    }
    else
    {
        p = pscalar;
        b = bscalar;
        nRows = nLocalRows;
    }

    if (gpuWorld != MPI_COMM_NULL)
    {
        // Upload potentially consolidated vectors to AmgX
        AMGX_vector_upload(AmgXP, nRows, 1, p);
        AMGX_vector_upload(AmgXRHS, nRows, 1, b);

        ierr = MPI_Barrier(gpuWorld); CHK;

        // Solve
        AMGX_solver_solve(solver, AmgXRHS, AmgXP);

        // Get the status of the solver
        AMGX_SOLVE_STATUS status;
        AMGX_solver_get_status(solver, &status);

        // Check whether the solver successfully solved the problem
        if (status != AMGX_SOLVE_SUCCESS)
        {
            fprintf(stderr, "AmgX solver failed to solve the system! "
                            "The error code is %d.\n",
                    status);
        }

        // Download data from device
        AMGX_vector_download(AmgXP, p);

        if(matrix.isConsolidated())
        {
            // AMGX_vector_download invokes a device to device copy, so it is essential that
            // the root rank blocks the host before other ranks copy from the consolidated solution
            CHECK(cudaDeviceSynchronize());
        }
    }

    // If the matrix is consolidated, scatter the solution
    if (matrix.isConsolidated())
    {
        // Must synchronise before each rank attempts to read from the consolidated solution
        ierr = MPI_Barrier(devWorld); CHK;

        const int* rowDispls = matrix.getRowDispls();

        // Ranks copy the portion of the solution they own into their rank-local buffers
        CHECK(cudaMemcpy((void **)pscalar, &p[rowDispls[myDevWorldRank]], sizeof(PetscScalar) * nLocalRows, cudaMemcpyDefault));

        // Sync as cudaMemcpy to IPC buffers so device to device copies, which are non-blocking w.r.t host
        // All ranks in devWorld have the same value for isConsolidated
        CHECK(cudaDeviceSynchronize());
    }

    ierr = MPI_Barrier(globalCpuWorld); CHK;
    */
}


/* \implements AmgXSolver::getIters */
void Foam::AmgXSolver::getIters(label &iter)
{
    // only processes using AmgX will try to get # of iterations
    // if (gpuProc == 0)
    AMGX_solver_get_iterations_number(solver, &iter);
}


/* \implements AmgXSolver::getResidual */
void Foam::AmgXSolver::getResidual(const label &iter, scalar &res)
{
    // only processes using AmgX will try to get residual
    //if (gpuProc == 0)
    AMGX_solver_get_iteration_residual(solver, iter, 0, &res);
}


// * * * * * * * * * * * * * Explicit instantiations  * * * * * * * * * * * //

#endif //endif del have_amgx

// ************************************************************************* //

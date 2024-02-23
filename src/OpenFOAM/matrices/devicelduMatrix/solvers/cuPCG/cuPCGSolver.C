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

#include "cuPCGSolver.H"
#include <limits>

#ifdef have_cuda
#include "cudaField.H"
#include "global.cuh"
#else
#include "cpuField.H"
#endif

// initialize cuPCGSolver::count to 0
template<template<class> class deviceField> int Foam::cuPCGSolver<deviceField>::count = 0;


// * * * * * * * * * * * * * * * * Constructors  * * * * * * * * * * * * * * //



// * * * * * * * * * * * * * * * Destructor * * * * * * * * * * * * * * * * * //

/* \implements cuPCGSolver::~cuPCGSolver */
template<template<class> class deviceField>
Foam::cuPCGSolver<deviceField>::~cuPCGSolver()
{
    if (isInitialised)
            finalize();
    }

// * * * * * * * * * * * * * * Member functions  * * * * * * * * * * * * * * * //

/* \implements cuPCGSolver::initialize*/
template<template<class> class deviceField>
void Foam::cuPCGSolver<deviceField>::initialize()
{
    // increase the number of cuPCGSolver instances
    count += 1;

    cusparseCreate(& cspHandle);
    // cusparseSetPointerMode(handle_csp, CUSPARSE_POINTER_MODE_DEVICE);

    isInitialised = true;
}

/* \implements cuPCGSolver::finalize */
template<template<class> class deviceField>
void Foam::cuPCGSolver<deviceField>::finalize()
{
    // skip if this instance has not been initialised
    if (!isInitialised)
    {
        fprintf(stderr,
                "This cuPCGWrapper has not been initialised. "
                "Please initialise it before finalization.\n");
    }

    CHECK_CUSPARSE(cusparseDestroy(cspHandle));
    CHECK_CUSPARSE(cusparseDestroyDnVec(cspXvec));
    CHECK_CUSPARSE(cusparseDestroyDnVec(cspYvec));
    CHECK_CUSPARSE(cusparseDestroySpMat(cspA));

    cudaFree(buffer);
    cudaFree(d_xVec);
    cudaFree(d_yVec);
    cudaFree(d_values);
    cudaFree(d_ownStart);
    cudaFree(d_colInd);

    // decrease the number of instances
    count -= 1;

    // change status
    isInitialised = false;
}

/* \implements cuPCGSolver::setOperator */
template<template<class> class deviceField>
void Foam::cuPCGSolver<deviceField>::setOperator
(
    const deviceCsrMatrix<deviceField>& matrix
)
{
    const label nNz = matrix.values().size();
    const label nRows = matrix.ownerStart().size()-1;
    
    //- Creation of the matrix descriptor
    cudaMalloc((void**)(&d_ownStart), (nRows+1)*sizeof(int32_t));
    cudaMalloc((void**)(&d_colInd), nNz*sizeof(int32_t));
    cudaMalloc((void**)(&d_values), nNz*sizeof(double));

    cudaMemcpy((void*)d_ownStart, (const void*)matrix.ownerStart().cdata(), sizeof(int32_t)*(nRows+1), cudaMemcpyDeviceToDevice);
    cudaMemcpy((void*)d_colInd, (const void*)matrix.colIndices().cdata(), sizeof(int32_t)*nNz, cudaMemcpyDeviceToDevice);
    cudaMemcpy((void*)d_values, (const void*)matrix.values().cdata(), sizeof(double)*nNz, cudaMemcpyDeviceToDevice);

    CHECK_CUSPARSE(
        cusparseCreateCsr(&cspA, (int64_t)nRows, (int64_t)nRows, (int64_t)nNz,
                          (void*)d_ownStart, (void*)d_colInd, (void*)d_values,
                          CUSPARSE_INDEX_32I, CUSPARSE_INDEX_32I, CUSPARSE_INDEX_BASE_ZERO, CUDA_R_64F)
    );

    //- Creation of the vector descriptors
    cudaMalloc((void**)(&d_xVec), nRows*sizeof(double));
    CHECK_CUSPARSE(cusparseCreateDnVec(&cspXvec, (int64_t)nRows, (void*)d_xVec, CUDA_R_64F));

    cudaMalloc((void**)(&d_yVec), nRows*sizeof(double));
    CHECK_CUSPARSE(cusparseCreateDnVec(&cspYvec, (int64_t)nRows, (void*)d_yVec, CUDA_R_64F));
}


/* \implements cuPCGSolver::updateOperator */
template<template<class> class deviceField>
void Foam::cuPCGSolver<deviceField>::updateOperator
(
    const deviceCsrMatrix<deviceField>& matrix
)
{
    const label nNz = matrix.values().size();
    
    cudaMemcpy((void*)d_values, (const void*)matrix.values().cdata(), sizeof(int32_t)*nNz, cudaMemcpyDeviceToDevice);
}

/* \implements cuPCGSolver::setOperator */
template<template<class> class deviceField>
void Foam::cuPCGSolver<deviceField>::cspSpMV
(
    const deviceField<Foam::scalar>& xVec,
    deviceField<Foam::scalar>& yVec
)
{
    label nRows = xVec.size();

    //- Copy of vector value in local vectors
    cudaMemcpy((void*)d_xVec, (const void*)xVec.cdata(), sizeof(double)*nRows, cudaMemcpyDeviceToDevice);

    cudaMemcpy((void*)d_yVec, (const void*)yVec.cdata(), sizeof(double)*nRows, cudaMemcpyDeviceToDevice);

    //- Matrixx multiplication
    const scalar zero = 0.0;
    const scalar one = 1.0;
    
    if(!buffer)
    {
        size_t bufferSize;

        CHECK_CUSPARSE(cusparseSpMV_bufferSize(cspHandle, CUSPARSE_OPERATION_NON_TRANSPOSE, (void*)(&one),
                                           cspA, cspXvec, (void*)(&zero), cspYvec,
                                           CUDA_R_64F, CUSPARSE_MV_ALG_DEFAULT, &bufferSize));
    
        cudaMalloc(&buffer, bufferSize);
    }
    
    CHECK_CUSPARSE(cusparseSpMV(cspHandle, CUSPARSE_OPERATION_NON_TRANSPOSE, (void*)(&one),
                                cspA, cspXvec, (void*)(&zero), cspYvec,
                                CUDA_R_64F, CUSPARSE_MV_ALG_DEFAULT, buffer));

    cudaDeviceSynchronize();

    cudaMemcpy((void*)yVec.data(), (const void*)d_yVec, sizeof(double)*nRows, cudaMemcpyDeviceToDevice);
}


// * * * * * * * * * * * * * Explicit instantiations  * * * * * * * * * * * //

#ifdef have_cuda
template class Foam::cuPCGSolver<Foam::cudaField>;
#else
template class Foam::cuPCGSolver<Foam::cpuField>;
#endif

// ************************************************************************* //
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

#ifdef have_cuda

#include "cspCsrMatrix.H"
#include <limits>
#include "cudaField.H"
#include "global.cuh"

/* initialize cspCsrMatrix::count to 0 */
int Foam::cspCsrMatrix::count = 0;


// * * * * * * * * * * * * * * * * Constructors  * * * * * * * * * * * * * * //



// * * * * * * * * * * * * * * * Destructor * * * * * * * * * * * * * * * * * //

/* \implements cspCsrMatrix::~cspCsrMatrix */
Foam::cspCsrMatrix::~cspCsrMatrix()
{
    if (isInitialised)
            finalize();
}

// * * * * * * * * * * * * * * Member functions  * * * * * * * * * * * * * * * //

/* \implements cspCsrMatrix::initialize*/
void Foam::cspCsrMatrix::initialize()
{
    // increase the number of cspCsrMatrix instances
    count += 1;

    cusparseCreate(& cspHandle);
    // cusparseSetPointerMode(handle_csp, CUSPARSE_POINTER_MODE_DEVICE);

    isInitialised = true;
}

/* \implements cspCsrMatrix::finalize */
void Foam::cspCsrMatrix::finalize()
{
    // skip if this instance has not been initialised
    if (!isInitialised)
    {
        fprintf(stderr,
                "This cuPCGWrapper has not been initialised. "
                "Please initialise it before finalization.\n");
    }

    CHECK_CUSPARSE(cusparseDestroyDnVec(cspXvec));
    CHECK_CUSPARSE(cusparseDestroyDnVec(cspYvec));
    CHECK_CUSPARSE(cusparseDestroySpMat(cspA));
    CHECK_CUSPARSE(cusparseDestroy(cspHandle));

    cudaFree(buffer);

    // decrease the number of instances
    count -= 1;

    // change status
    isInitialised = false;
}

/* \implements cspCsrMatrix::setOperator */
void Foam::cspCsrMatrix::setOperator()
{
    const label nNz = this->values().size();
    const label nRows = this->ownerStart().size()-1;

    CHECK_CUSPARSE(
        cusparseCreateCsr(&cspA, (int64_t)nRows, (int64_t)nRows, (int64_t)nNz,
                          (void*)this->ownerStart().cdata(), (void*)this->colIndices().cdata(), (void*)this->values().cdata(),
                          CUSPARSE_INDEX_32I, CUSPARSE_INDEX_32I, CUSPARSE_INDEX_BASE_ZERO, CUDA_R_64F)
    );
}


/* \implements cspCsrMatrix::setOperator */
void Foam::cspCsrMatrix::cspSpMV
(
    const cudaField<Foam::scalar>& xVec,
    cudaField<Foam::scalar>& yVec
)
{
    label nRows = xVec.size();

    if(cspXvec == NULL)
    {
        CHECK_CUSPARSE(cusparseCreateDnVec(&cspXvec, (int64_t)nRows, (void*)xVec.cdata(), CUDA_R_64F));
        CHECK_CUSPARSE(cusparseCreateDnVec(&cspYvec, (int64_t)nRows, (void*)yVec.data(), CUDA_R_64F));
    }
    else
    {
        CHECK_CUSPARSE(cusparseDnVecSetValues(cspXvec, (void*)xVec.cdata()));
        CHECK_CUSPARSE(cusparseDnVecSetValues(cspYvec, (void*)yVec.data()));
    }

    //- Matrix multiplication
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
}


// * * * * * * * * * * * * * Explicit instantiations  * * * * * * * * * * * //

// ************************************************************************* //

#endif
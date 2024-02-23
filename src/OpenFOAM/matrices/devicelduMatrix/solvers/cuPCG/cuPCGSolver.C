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
    Info << "sto per allocare d_ownerStart" << nl;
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

    Info << "ho allcoato tutto" << nl;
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

/*template<template<class> class deviceField>
void Foam::cuPCGSolver<deviceField>::solve
(
    deviceField<Foam::scalar>& psi,
    const deviceField<Foam::scalar>& source,
    const direction cmpt,
    int logLevel
)
{
    solverPerformance solverPerf
    (
        devicelduMatrix<deviceField>::preconditioner::getName(this->controlDict_) + word(this->typeName_()),
        this->fieldName_
    );
    #define L1(field) field.normL1()
    #define isLog3 this->logLevel >= 3

    label nCells = psi.size();
    // label nNz = csrMatrix.values().size();

    deviceField<Foam::scalar> pA(nCells, scalar(0.0));

    deviceField<Foam::scalar> wA(nCells, scalar(0.0));

    scalar wArA = solverPerf.great_;
    scalar wArAold = wArA;

    // --- Calculate A.psi
    if (isLog3) printf("\t====\t%28s = %23.16e\n", "wArA (initial)", wArA);
    
    double * d_wA;
    cudaMalloc((void**)(&d_wA), sizeof(double)*nCells);
    cudaMemcpy((void*)d_wA, (const void*)wA.cdata(), sizeof(double)*nCells, cudaMemcpyDeviceToDevice);
    cusparseDnVecDescr_t cspwA;
    CHECK_CUSPARSE(cusparseCreateDnVec(&cspwA, (int64_t)nCells, (void*)d_wA, CUDA_R_64F));

    double * d_psi;
    cudaMalloc((void**)(&d_psi), sizeof(double)*nCells);
    cudaMemcpy((void*)d_psi, (const void*)psi.cdata(), sizeof(double)*nCells, cudaMemcpyDeviceToDevice);
    cusparseDnVecDescr_t cspPsi;
    CHECK_CUSPARSE(cusparseCreateDnVec(&cspPsi, (int64_t)nCells, (void*)d_psi, CUDA_R_64F));

    const scalar zero = 0.0;
    const scalar one = 1.0;
    size_t bufferSize;
    void * buffer;
    
    CHECK_CUSPARSE(cusparseSpMV_bufferSize(cspHandle, CUSPARSE_OPERATION_NON_TRANSPOSE, (void*)(&one),
                                           cspA, cspPsi, (void*)(&zero), cspwA,
                                           CUDA_R_64F, CUSPARSE_MV_ALG_DEFAULT, &bufferSize));
    
    cudaMalloc(&buffer, bufferSize);
 
    CHECK_CUSPARSE(cusparseSpMV(cspHandle, CUSPARSE_OPERATION_NON_TRANSPOSE, (void*)(&one),
                                cspA, cspPsi, (void*)(&zero), cspwA,
                                CUDA_R_64F, CUSPARSE_MV_ALG_DEFAULT, buffer));

    cudaDeviceSynchronize();

    cudaMemcpy((void*)wA.data(), (const void*)d_wA, sizeof(double)*nCells, cudaMemcpyDeviceToDevice);

    CHECK_CUSPARSE(cusparseDestroyDnVec(cspwA));
    CHECK_CUSPARSE(cusparseDestroyDnVec(cspPsi));
    cudaFree(buffer);
    cudaFree(d_wA);
    cudaFree(d_psi);

    // this->matrix_.Amul(wA, psi); //, interfaceBouCoeffs_, interfaces_, cmpt
    if (isLog3) printf("\t====\t%28s = %23.16e\n", "|psi|_L1 (initial)", L1(psi));
    if (isLog3) printf("\t====\t%28s = %23.16e\n", "|wA|_L1 = |A*psi|_L1", L1(wA));

    // --- Calculate initial residual field
    if (isLog3) printf("\t====\t%28s = %23.16e\n", "|source|_L1", L1(source));
    deviceField<Foam::scalar> rA(nCells); // deviceField<Foam::scalar> rA(source - wA);
    rA = source;
    rA -= wA;
    if (isLog3) printf("\t====\t%28s = %23.16e\n", "|rA|_L1 (initial)", L1(rA));

    // matrix().setResidualField
    // (
    //     ConstPrecisionAdaptor<scalar, solveScalar>(rA)(),
    //     fieldName_,
    //     true
    // );

    // --- Calculate normalisation factor
    scalar normFactor = this->normFactor(psi, source, wA, pA);
    if (isLog3) printf("\t====\t%28s = %23.16e\n", "Normalisation factor", normFactor);

    if ((this->logLevel >= 2) || (lduMatrix::debug >= 2))
    {
        Info<< "   Normalisation factor = " << normFactor << endl;
    }

    // --- Calculate normalised residual norm
    solverPerf.initialResidual() =
        rA.normL1()/normFactor;
    solverPerf.finalResidual() = solverPerf.initialResidual();
    if (isLog3) printf("\t====\t%28s = %23.16e\n", "SolverPerf.initialResidual()", solverPerf.initialResidual());

    // --- Check convergence, solve if not converged
    if
    (
        this->minIter_ > 0
     || !solverPerf.checkConvergence(this->tolerance_, this->relTol_, this->logLevel)
    )
    {
        // --- Select and construct the preconditioner
        if (!this->preconPtr_)
        {
            this->preconPtr_ = devicelduMatrix<deviceField>::preconditioner::New
            (
                *this,
                this->controlDict_
            );
        }

        // --- Solver iteration
        do
        {
            // --- Store previous wArA
            wArAold = wArA;

            // --- Precondition residual
            this->preconPtr_->precondition(wA, rA, cmpt);
            // wA = rA;
            if (isLog3) printf("\t====\t%28s = %23.16e\n", "|wA|_L1 = |M^-1*rA|_L1", L1(wA));

            // --- Update search directions:
            wArA = wA.dot(rA);
            if (isLog3) printf("\t====\t%28s = %23.16e\n", "wArA = dot(wA,rA)", wArA);

            if (solverPerf.nIterations() == 0)
            {
                if (isLog3) printf("\t====\tNo beta for the first iteration!\n");
                pA = wA;
                if (isLog3) printf("\t====\t%28s = %23.16e\n", "|pA|_L1 = |wA|_L1", L1(wA));
            }
            else
            {
                const scalar beta = wArA/wArAold;
                if (isLog3) printf("\t====\t%28s = %23.16e\n", "beta = wArA/wArAold", beta);
                pA.aypx(beta, wA);
                if (isLog3) printf("\t====\t%28s = %23.16e\n", "|pA|_L1 = |wA+beta*pA|_L1", L1(pA));
            }


            // --- Update preconditioned residual
            this->matrix_.Amul(wA, pA); // , interfaceBouCoeffs_, interfaces_, cmpt
            if (isLog3) printf("\t====\t%28s = %23.16e\n", "|wA|_L1 = |A*pA|_L1", L1(wA));

            scalar wApA = wA.dot(pA);
            if (isLog3) printf("\t====\t%28s = %23.16e\n", "wApA = dot(wA,pA)", wApA);

            // --- Test for singularity
            if (solverPerf.checkSingularity(mag(wApA)/normFactor)) break;


            // --- Update solution and residual:

            const scalar alpha = wArA/wApA;
            if (isLog3) printf("\t====\t%28s = %23.16e\n", "alpha = wArA/wApA", alpha);

            if (isLog3) printf("\t====\t%28s = %23.16e\n", "|psi|_L1 (before update)", L1(psi));
            if (isLog3) printf("\t====\t%28s = %23.16e\n", "|rA|_L1  (before update)", L1(rA));
            psi.axpy(alpha, pA);
            rA.axpy(-alpha, wA);
            if (isLog3) printf("\t====\t%28s = %23.16e\n", "|psi|_L1 (after update)", L1(psi));
            if (isLog3) printf("\t====\t%28s = %23.16e\n", "|rA|_L1  (after update)", L1(rA));

            solverPerf.finalResidual() =
                rA.normL1()
               /normFactor;
            if (isLog3) printf("\t====\t%28s = %23.16e\n", "solverPerf.finalResidual()", solverPerf.finalResidual());

        } while
        (
            (
              ++solverPerf.nIterations() < this->maxIter_
            && !solverPerf.checkConvergence(this->tolerance_, this->relTol_, this->logLevel)
            )
         || solverPerf.nIterations() < this->minIter_
        );
    }

    // if (preconPtr_)
    // {
    //     preconPtr_->setFinished(solverPerf);
    // }

    // matrix().setResidualField
    // (
    //     ConstPrecisionAdaptor<scalar, solveScalar>(rA)(),
    //     fieldName_,
    //     false
    // );



    return solverPerf;
}*/


// * * * * * * * * * * * * * Explicit instantiations  * * * * * * * * * * * //

#ifdef have_cuda
template class Foam::cuPCGSolver<Foam::cudaField>;
#else
template class Foam::cuPCGSolver<Foam::cpuField>;
#endif

// ************************************************************************* //
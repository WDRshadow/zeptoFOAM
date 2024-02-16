/*---------------------------------------------------------------------------*\
  =========                 |
  \\      /  F ield         | OpenFOAM: The Open Source CFD Toolbox
   \\    /   O peration     |
    \\  /    A nd           | www.openfoam.com
     \\/     M anipulation  |
-------------------------------------------------------------------------------
    Copyright (C) 2011-2017 OpenFOAM Foundation
    Copyright (C) 2019-2023 OpenCFD Ltd.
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

#include "deviceCuPCG.H"
#include "direction.H"
#include "devicelduMatrix.H"
#include "deviceCsrMatrix.H"
#ifdef have_cuda
#include "cudaField.H"
#include "global.cuh"
#include <cusparse.h>
#include <cuda_runtime.h>
#else
#include "cpuField.H"
#endif

#include "kernels.H"

// * * * * * * * * * * * * * * Static Data Members * * * * * * * * * * * * * //

namespace Foam
{
#ifdef have_cuda
    defineTemplateTypeNameAndDebugWithName(deviceCuPCG<cudaField>, "cuPCG", 0);

    devicelduMatrix<cudaField>::solver::addsymMatrixConstructorToTable<deviceCuPCG<cudaField>>
        addcudadeviceCuPCGSymMatrixConstructorToTable_;

#else
    defineTemplateTypeNameAndDebugWithName(deviceCuPCG<cpuField>, "cuPCG", 0);

    devicelduMatrix<cpuField>::solver::addsymMatrixConstructorToTable<deviceCuPCG<cpuField>>
        addcpudeviceCuPCGSymMatrixConstructorToTable_;
#endif
}


// * * * * * * * * * * * * * * * * Constructors  * * * * * * * * * * * * * * //

template<template<class> class deviceField>
Foam::deviceCuPCG<deviceField>::deviceCuPCG
(
    const word& fieldName,
    const devicelduMatrix<deviceField>& matrix,
    // const FieldField<Field, scalar>& interfaceBouCoeffs,
    // const FieldField<Field, scalar>& interfaceIntCoeffs,
    // const lduInterfaceFieldPtrsList& interfaces,
    const dictionary& solverControls
)
:
    devicelduMatrix<deviceField>::solver
    (
        fieldName,
        matrix,
        // interfaceBouCoeffs,
        // interfaceIntCoeffs,
        // interfaces,
        solverControls
    )
{}


// * * * * * * * * * * * * * * * Member Functions  * * * * * * * * * * * * * //

template<template<class> class deviceField>
Foam::solverPerformance Foam::deviceCuPCG<deviceField>::solve
(
    deviceField<Foam::scalar>& psi,
    const deviceField<Foam::scalar>& source,
    const direction cmpt
) const
{

    solverPerformance solverPerf
    (
        devicelduMatrix<deviceField>::preconditioner::getName(this->controlDict_) + word(this->typeName_()),
        this->fieldName_
    );
    #define L1(field) field.normL1()
    #define isLog3 this->log_ >= 3

    //- Definitions necessary to use cusparse
    deviceCsrMatrix<deviceField> csrMatrix;
    csrMatrix.applyPermutation(this->matrix_);

    cusparseHandle_t handleCsp;
    cusparseSpMatDescr_t cspMatrix;
    cudaStream_t stream;
    void* cspBuffer;
    size_t bufferSize;

    CHECK_CUSPARSE(cusparseCreate(& handleCsp));
    // CHECK_CUSPARSE(cusparseSetPointerMode(handleCsp, CUSPARSE_POINTER_MODE_DEVICE));
    // CHECK_CUSPARSE(cusparseSetStream(handleCsp, stream));
   
    label nCells = psi.size();
    label nNz = csrMatrix.values().size();
    // void * matValues = const_cast<scalar*>(csrMatrix.values().cdata());
    // void * ownStart = const_cast<label*>(csrMatrix.ownerStart().cdata());
    // void * colInd = const_cast<label*>(csrMatrix.colIndices().cdata());
    const scalar * matValues = csrMatrix.values().cdata();
    const label * ownStart = csrMatrix.ownerStart().cdata();
    const label * colInd = csrMatrix.colIndices().cdata();

    CHECK_CUSPARSE(cusparseCreateCsr(&cspMatrix, (int64_t)nCells, (int64_t)nCells, (int64_t)nNz,
                                     (void*)csrMatrix.ownerStart().cdata(), (void*)csrMatrix.colIndices().cdata(), (void*)csrMatrix.values().cdata(),
                                     CUSPARSE_INDEX_32I, CUSPARSE_INDEX_32I, CUSPARSE_INDEX_BASE_ZERO, CUDA_R_64F));

    Info << "ownerStart: [";
    cudaKernels::printDeviceInteger(csrMatrix.ownerStart().cdata(), nCells+1);
    cudaDeviceSynchronize();
    Info << "]\n";

    Info << "columnIndeces: [";
    cudaKernels::printDeviceInteger(csrMatrix.colIndices().cdata(), nNz);
    cudaDeviceSynchronize();
    Info << "]\n";

    deviceField<Foam::scalar> pA(nCells, scalar(0.0));

    deviceField<Foam::scalar> wA(nCells, scalar(0.0));

    scalar wArA = solverPerf.great_;
    scalar wArAold = wArA;

    // --- Calculate A.psi
    if (isLog3) printf("\t====\t%28s = %23.16e\n", "wArA (initial)", wArA);
    
    cusparseDnVecDescr_t cspwA;
    CHECK_CUSPARSE(cusparseCreateDnVec(&cspwA, (int64_t)nCells, (void*)wA.data(), CUDA_R_64F));

    Info << "wA: [";
    cudaKernels::printDeviceDouble(wA.cdata(), nCells);
    cudaDeviceSynchronize();
    Info << "]\n";
    
    cusparseDnVecDescr_t cspPsi;
    CHECK_CUSPARSE(cusparseCreateDnVec(&cspPsi, (int64_t)nCells, (void*)psi.data(), CUDA_R_64F));

    Info << "psi: [";
    cudaKernels::printDeviceDouble(psi.cdata(), nCells);
    cudaDeviceSynchronize();
    Info << "]\n";

    Info << "vettori allocati" << nl;

    const scalar zero = 0.0;
    const scalar one = 1.0;
    // double * d_one;
    // double * d_zero;
    // cudaMalloc((void**)(&d_one), sizeof(double));
    // cudaMalloc((void**)(&d_zero), sizeof(double));
    // cudaMemcpy(d_one, &one, sizeof(double), cudaMemcpyHostToDevice);
    // cudaMemcpy(d_zero, &zero, sizeof(double), cudaMemcpyHostToDevice);
    
    CHECK_CUSPARSE(cusparseSpMV_bufferSize(handleCsp, CUSPARSE_OPERATION_NON_TRANSPOSE, (void*)(&one),
                                           cspMatrix, cspPsi, (void*)(&zero), cspwA,
                                           CUDA_R_64F, CUSPARSE_MV_ALG_DEFAULT, &bufferSize));
    
    Info << "Buffer size get: " << bufferSize << nl;
    int err = CHECK_CUDA_ERROR(cudaMalloc(&cspBuffer, bufferSize));
    if (err != 0)
    {
        FatalErrorInFunction << "ERROR: cudaMalloc returned " << err << abort(FatalError);
    }
    Info << "Buffer allocated" << nl;

    Info << "psi: [";
    cudaKernels::printDeviceDouble(psi.cdata(), nCells);
    cudaDeviceSynchronize();
    Info << "]\n";
   
    CHECK_CUSPARSE(cusparseSpMV(handleCsp, CUSPARSE_OPERATION_NON_TRANSPOSE, (void*)(&one),
                                cspMatrix, cspPsi, (void*)(&zero), cspwA,
                                CUDA_R_64F, CUSPARSE_MV_ALG_DEFAULT, cspBuffer));

    Info << "Prodotto eseguito" << nl;

    Info << "psi: [";
    cudaKernels::printDeviceDouble(psi.cdata(), nCells);
    cudaDeviceSynchronize();
    Info << "]\n";

    cudaDeviceSynchronize();
  
    // void * waTmp = wA.data();
    // const scalar * waOld = wA.cdata();

    // Info << "puntatore riassegnato" << nl;

    // int64_t size = nCells;
    // cudaDataType waType = CUDA_R_64F;
    // CHECK_CUSPARSE(cusparseDnVecGetValues(cspwA, &waTmp));

    // Info << "vettore rimandato" << nl;

    // bool test = false;
    // /*for(int i=0; i<nCells; ++i){
    //     if(wA.data()[i] == waOld[i]) test = true;
    // }*/
    // Info << "waOld: " << nl;
    // cudaKernels::printDeviceDouble(waOld, nCells);

    // if(test == true) Info << "il get non ha funzionato" << nl;
    // else Info << "i vettori sono diversi" << nl;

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

    if ((this->log_ >= 2) || (lduMatrix::debug >= 2))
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
     || !solverPerf.checkConvergence(this->tolerance_, this->relTol_, this->log_)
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
            && !solverPerf.checkConvergence(this->tolerance_, this->relTol_, this->log_)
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
}

// * * * * * * * * * * * * * Explicit instantiations  * * * * * * * * * * * //

#ifdef have_cuda
template class Foam::deviceCuPCG<Foam::cudaField>;
#else
template class Foam::deviceCuPCG<Foam::cpuField>;
#endif

// ************************************************************************* //

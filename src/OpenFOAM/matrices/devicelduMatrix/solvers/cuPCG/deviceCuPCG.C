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

#ifdef have_cuda

#include "deviceCuPCG.H"
#include "direction.H"
#include "devicelduMatrix.H"
#include "cuPCGLinearSolverContext.H"
#include "linearSolverContextTable.H"
#include "cspCsrMatrix.H"
#include "global.cuh"

// * * * * * * * * * * * * * * Static Data Members * * * * * * * * * * * * * //

namespace Foam
{
    defineTypeNameAndDebug(deviceCuPCG, 0);

    devicelduMatrix<cudaField>::solver::addsymMatrixConstructorToTable<deviceCuPCG>
        addcpudeviceCuPCGSymMatrixConstructorToTable_;
}


// * * * * * * * * * * * * * * * * Constructors  * * * * * * * * * * * * * * //

Foam::deviceCuPCG::deviceCuPCG
(
    const word& fieldName,
    const devicelduMatrix<cudaField>& matrix,
    const FieldField<cudaField, scalar>& interfaceBouCoeffs,
    const FieldField<cudaField, scalar>& interfaceIntCoeffs,
    const UPtrList<const devicelduInterfaceField<cudaField>>& interfaces,
    const dictionary& solverControls
)
:
    devicelduMatrix<cudaField>::solver
    (
        fieldName,
        matrix,
        interfaceBouCoeffs,
        interfaceIntCoeffs,
        interfaces,
        solverControls
    ),
    eqName_(fieldName)
{}


// * * * * * * * * * * * * * * * Member Functions  * * * * * * * * * * * * * //

Foam::solverPerformance Foam::deviceCuPCG::solve
(
    cudaField<Foam::scalar>& psi,
    const cudaField<Foam::scalar>& source,
    const direction cmpt
) const
{
    solverPerformance solverPerf
    (
        devicelduMatrix<cudaField>::preconditioner::getName(this->controlDict_) + word(this->typeName_()),
        this->fieldName_
    );

    const fvMesh& fvm = dynamicCast<const fvMesh>(this->matrix_.mesh().openFoamMesh().thisDb());

    const linearSolverContextTable<cuPCGLinearSolverContext>& contexts =
        linearSolverContextTable<cuPCGLinearSolverContext>::New(fvm);

    cuPCGLinearSolverContext& ctx = contexts.getContext(eqName_);

    if (!ctx.loaded())
    {
        FatalErrorInFunction
            << "Could not initialize cuPCG" << nl << abort(FatalError);
    }

    cspCsrMatrix& Amat = ctx.cspCsrA;

    Amat.applyPermutation(this->matrix_);

    label nCells = psi.size();
    // label nNz = Amat.values().size();

    if(!ctx.initialized())
    {
        Info<< "Initializing CuPCG Linear Solver " << eqName_ << nl;

        Amat.setOperator();

        ctx.initialized() = true;
    }

    #define L1(field) field.normL1()
    #define isLog3 this->log_ >= 3

    cudaField<Foam::scalar> pA(nCells, scalar(0.0));

    cudaField<Foam::scalar> wA(nCells, scalar(0.0));

    scalar wArA = solverPerf.great_;
    scalar wArAold = wArA;

    // --- Calculate A.psi
    if (isLog3) printf("\t====\t%28s = %23.16e\n", "wArA (initial)", wArA);
    
    Amat.cspSpMV(psi, wA);
    // this->matrix_.Amul(wA, psi); //, interfaceBouCoeffs_, interfaces_, cmpt
    if (isLog3) printf("\t====\t%28s = %23.16e\n", "|psi|_L1 (initial)", L1(psi));
    if (isLog3) printf("\t====\t%28s = %23.16e\n", "|wA|_L1 = |A*psi|_L1", L1(wA));

    // --- Calculate initial residual field
    if (isLog3) printf("\t====\t%28s = %23.16e\n", "|source|_L1", L1(source));
    cudaField<Foam::scalar> rA(nCells); // cudaField<Foam::scalar> rA(source - wA);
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
            this->preconPtr_ = devicelduMatrix<cudaField>::preconditioner::New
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
            Amat.cspSpMV(pA, wA);
            // this->matrix_.Amul(wA, pA); // , interfaceBouCoeffs_, interfaces_, cmpt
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

    ctx.performance = solverPerf;

    return ctx.performance;
}

#endif

// ************************************************************************* //

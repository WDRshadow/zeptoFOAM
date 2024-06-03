/*---------------------------------------------------------------------------*\
-------------------------------------------------------------------------------
    Copyright (C) 2023-2024 CINECA
-------------------------------------------------------------------------------
License
    This file is part of zeptoFOAM.

    zeptoFOAM is free software: you can redistribute it and/or modify
    it under the terms of the GNU General Public License as published by
    the Free Software Foundation, either version 3 of the License, or
    (at your option) any later version.

    zeptoFOAM is distributed in the hope that it will be useful, but
    WITHOUT ANY WARRANTY; without even the implied warranty of MERCHANTABILITY
    or FITNESS FOR A PARTICULAR PURPOSE.  See the GNU General Public License
    for more details.

    You should have received a copy of the GNU General Public License
    along with zeptoFOAM.
    If not, see <http://www.gnu.org/licenses/>.

\*---------------------------------------------------------------------------*/

#ifdef have_cuda

#include "deviceCuPCG.H"
#include "direction.H"
#include "devicelduMatrix.H"
#include "cuPCGLinearSolverContext.H"
#include "linearSolverContextTable.H"
#include "cspCsrMatrix.H"
#include "cudaError.H"

// * * * * * * * * * * * * * * Static Data Members * * * * * * * * * * * * * //

namespace Foam
{
    defineTypeNameAndDebug(deviceCuPCG, 0);

    devicelduMatrix::solver::addsymMatrixConstructorToTable<deviceCuPCG>
        addcpudeviceCuPCGSymMatrixConstructorToTable_;
}

#ifdef have_cuda
Foam::devicePCGExecutor Foam::deviceCuPCG::exec_ = cudaPCGExecutor();
#else
Foam::devicePCGExecutor Foam::deviceCuPCG::exec_ = cpuPCGExecutor();
#endif

// * * * * * * * * * * * * * * * * Constructors  * * * * * * * * * * * * * * //

Foam::deviceCuPCG::deviceCuPCG
(
    const word& fieldName,
    const devicelduMatrix& matrix,
    const FieldField<deviceField, scalar>& interfaceBouCoeffs,
    const FieldField<deviceField, scalar>& interfaceIntCoeffs,
    const UPtrList<const devicelduInterfaceField>& interfaces,
    const dictionary& solverControls
)
:
    devicelduMatrix::solver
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
    deviceField<Foam::scalar>& psi,
    const deviceField<Foam::scalar>& source,
    const direction cmpt
) const
{
    solverPerformance solverPerf
    (
        devicelduMatrix::preconditioner::getName(this->controlDict_) + word(this->typeName_()),
        this->fieldName_
    );

    const fvMesh& fvm = dynamicCast<const fvMesh>(this->matrix_.mesh().openFoamMesh().thisDb());

    const linearSolverContextTable<cuPCGLinearSolverContext>& contexts =
        linearSolverContextTable<cuPCGLinearSolverContext>::New(fvm);

    cuPCGLinearSolverContext& ctx = contexts.getContext(eqName_, &controlDict_);

    if (!ctx.loaded())
    {
        FatalErrorInFunction
            << "Could not initialize cuPCG" << nl << abort(FatalError);
    }

    cspCsrMatrix& Amat = ctx.cspCsrA;

    Amat.applyPermutation(this->matrix_);

    label nCells = psi.size();
    // label nNz = Amat.values().size();

    scalar* __restrict__ psiPtr = psi.begin();

    if(!ctx.initialized())
    {
        Info<< "Initializing CuPCG Linear Solver " << eqName_ << nl;

        Amat.setOperator();

        ctx.initialized() = true;
    }

    deviceField<Foam::scalar> pA(nCells, Zero);
    scalar* __restrict__ pAPtr = pA.begin();

    deviceField<Foam::scalar> wA(nCells, Zero);
    scalar* __restrict__ wAPtr = wA.begin();

    scalar wArA = solverPerf.great_;
    scalar wArAold = wArA;

    // --- Calculate A.psi

    Amat.cspSpMV(psi, wA);
    // this->matrix_.Amul(wA, psi); //, interfaceBouCoeffs_, interfaces_, cmpt

    // --- Calculate initial residual field
    deviceField<Foam::scalar> rA(nCells); // deviceField<Foam::scalar> rA(source - wA);
    rA = source;
    rA -= wA;
    scalar* __restrict__ rAPtr = rA.begin();

    // matrix().setResidualField
    // (
    //     ConstPrecisionAdaptor<scalar, solveScalar>(rA)(),
    //     fieldName_,
    //     true
    // );

    // --- Calculate normalisation factor
    scalar normFactor = this->normFactor(psi, source, wA, pA);

    if ((this->log_ >= 2) || (devicelduMatrix::debug >= 2))
    {
        Info<< "   Normalisation factor = " << normFactor << endl;
    }

    // --- Calculate normalised residual norm
    solverPerf.initialResidual() =
        gSumMag(rA, this->matrix().mesh().openFoamMesh().comm())/normFactor;
    solverPerf.finalResidual() = solverPerf.initialResidual();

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
            this->preconPtr_ = devicelduMatrix::preconditioner::New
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

            // --- Update search directions:
            wArA = gSumProd(wA, rA, this->matrix().mesh().openFoamMesh().comm());

            if (solverPerf.nIterations() == 0)
            {
                pA = wA;
            }
            else
            {
                const scalar beta = wArA/wArAold;

                std::visit
                (
                    [nCells, beta, &wAPtr, &pAPtr]
                    (const auto& exec)
                    { exec.aypxLoop(nCells, beta, wAPtr, pAPtr); },
                    exec_
                );

            }


            // --- Update preconditioned residual
            Amat.cspSpMV(pA, wA);
            // this->matrix_.Amul(wA, pA); // , interfaceBouCoeffs_, interfaces_, cmpt

            scalar wApA = gSumProd(wA, pA, this->matrix().mesh().openFoamMesh().comm());

            // --- Test for singularity
            if (solverPerf.checkSingularity(mag(wApA)/normFactor)) break;


            // --- Update solution and residual:

            const scalar alpha = wArA/wApA;

            std::visit
            (
                [nCells, alpha, &pAPtr, &wAPtr, &psiPtr, &rAPtr]
                (const auto& exec)
                { exec.axpyLoop(nCells, alpha, pAPtr, wAPtr, psiPtr, rAPtr); },
                exec_
            );

            solverPerf.finalResidual() =
                gSumMag(rA, this->matrix().mesh().openFoamMesh().comm())
               /normFactor;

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

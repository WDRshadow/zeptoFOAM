/*---------------------------------------------------------------------------*\
-------------------------------------------------------------------------------
    Copyright (C) 2023-2024 CINECA
    Copyright (C) 2011-2017 OpenFOAM Foundation
    Copyright (C) 2019-2022 OpenCFD Ltd.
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

#include "devicePBiCG.H"
#include "direction.H"
#include "devicelduMatrix.H"
#include "deviceField.H"

// * * * * * * * * * * * * * * Static Data Members * * * * * * * * * * * * * //

#ifdef have_cuda
Foam::devicePBiCGExecutor Foam::devicePBiCG::exec_ = cudaPBiCGExecutor();
#else
Foam::devicePBiCGExecutor Foam::devicePBiCG::exec_ = cpuPBiCGExecutor();
#endif

namespace Foam
{
    defineTypeNameAndDebug(devicePBiCG, 0);

    devicelduMatrix::solver::addasymMatrixConstructorToTable<devicePBiCG>
        adddevicePBiCGAsymMatrixConstructorToTable_;

}


// * * * * * * * * * * * * * * * * Constructors  * * * * * * * * * * * * * * //

Foam::devicePBiCG::devicePBiCG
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
    )
{}


// * * * * * * * * * * * * * * * Member Functions  * * * * * * * * * * * * * //

Foam::solverPerformance Foam::devicePBiCG::solve
(
    deviceField<Foam::scalar>& psi,
    const deviceField<Foam::scalar>& source,
    const direction cmpt
) const
{
    // PrecisionAdaptor<solveScalar, scalar> tpsi(psi_s);
    // deviceField<scalar>& psi = tpsi.ref();

    // --- Setup class containing solver performance data
    solverPerformance solverPerf
    (
        devicelduMatrix::preconditioner::getName(this->controlDict_) + word(this->typeName_()),
        this->fieldName_
    );

    label nCells = psi.size();

    scalar* __restrict__ psiPtr = psi.begin();

    deviceField<Foam::scalar> pA(nCells);
    scalar* __restrict__ pAPtr = pA.begin();

    deviceField<Foam::scalar> wA(nCells);
    scalar* __restrict__ wAPtr = wA.begin();

    // --- Calculate A.psi
    this->matrix_.Amul(wA, psi, this->interfaceBouCoeffs_, this->interfaces_, cmpt);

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

    // --- Calculate   normalisation factor
    scalar normFactor = this->normFactor(psi, source, wA, pA);

    if ((this->log_ >= 2) || (devicelduMatrix::debug >= 2))
    {
        Info<< "   Normalisation factor = " << normFactor << endl;
    }

    // --- Calculate normalised residual norm
    solverPerf.initialResidual() =
        gSumMag(rA, this->matrix().mesh().openFoamMesh().comm())
        /normFactor;
    solverPerf.finalResidual() = solverPerf.initialResidual();

    // --- Check convergence, solve if not converged
    if
    (
        this->minIter_ > 0
     || !solverPerf.checkConvergence(this->tolerance_, this->relTol_, this->log_)
    )
    {

        deviceField<Foam::scalar> pT(nCells); //, 0);
        scalar* __restrict__ pTPtr = pT.begin();

        deviceField<Foam::scalar> wT(nCells); //, 0);
        scalar* __restrict__ wTPtr = wT.begin();

        // --- Calculate T.psi
        this->matrix_.Tmul(wT, psi, this->interfaceIntCoeffs_, this->interfaces_, cmpt);

        // --- Calculate initial transpose residual field
        deviceField<Foam::scalar> rT(nCells);
        rT = source;
        rT -= wT;
        scalar* __restrict__ rTPtr = rT.begin();

        // --- Initial value not used
        scalar wArT = 0;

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
            // --- Store previous wArT
            const scalar wArTold = wArT;

            // --- Precondition residuals
            this->preconPtr_->precondition(wA, rA, cmpt);
            this->preconPtr_->preconditionT(wT, rT, cmpt);

            // --- Update search directions:
            wArT = gSumProd(wA, rT, this->matrix().mesh().openFoamMesh().comm());

            if (solverPerf.nIterations() == 0)
            {
                pA = wA;
                pT = wT;
            }
            else
            {
                const scalar beta = wArT/wArTold;

                std::visit
                (
                    [nCells, beta, &wAPtr, &wTPtr, &pAPtr, &pTPtr]
                    (const auto& exec)
                    { exec.aypxLoop(nCells, beta, wAPtr, wTPtr, pAPtr, pTPtr); },
                    exec_
                );

            }


            // --- Update preconditioned residual
            this->matrix_.Amul(wA, pA, this->interfaceBouCoeffs_, this->interfaces_, cmpt);
            this->matrix_.Tmul(wT, pT, this->interfaceIntCoeffs_, this->interfaces_, cmpt);

            scalar wApT = gSumProd(wA, pT, this->matrix().mesh().openFoamMesh().comm());

            // --- Test for singularity
            if (solverPerf.checkSingularity(mag(wApT)/normFactor))
            {
                break;
            }


            // --- Update solution and residual:

            const scalar alpha = wArT/wApT;

            std::visit
            (
                [nCells, alpha, &pAPtr, &wAPtr, &wTPtr, &psiPtr, &rAPtr, &rTPtr]
                (const auto& exec)
                { exec.axpyLoop(nCells, alpha, pAPtr, wAPtr, wTPtr, psiPtr, rAPtr, rTPtr); },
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

    // Recommend PBiCGStab if PBiCG fails to converge
    // const label upperMaxIters = max(maxIter_, lduMatrix::defaultMaxIter);

    // if (solverPerf.nIterations() > upperMaxIters)
    // {
    //     FatalErrorInFunction
    //         << "PBiCG has failed to converge within the maximum iterations: "
    //         << upperMaxIters << nl
    //         << "    Please try the more robust PBiCGStab solver."
    //         << exit(FatalError);
    // }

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

// ************************************************************************* //

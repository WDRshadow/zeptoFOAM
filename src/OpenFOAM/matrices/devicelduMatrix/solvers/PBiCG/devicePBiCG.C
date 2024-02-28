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

#include "devicePBiCG.H"
#include "direction.H"
#include "devicelduMatrix.H"
#ifdef have_cuda
#include "cudaField.H"
#else
#include "cpuField.H"
#endif

// * * * * * * * * * * * * * * Static Data Members * * * * * * * * * * * * * //

namespace Foam
{
#ifdef have_cuda
    defineTemplateTypeNameAndDebugWithName(devicePBiCG<cudaField>, "PBiCG", 0);

    devicelduMatrix<cudaField>::solver::addasymMatrixConstructorToTable<devicePBiCG<cudaField>>
        addcudadevicePBiCGAsymMatrixConstructorToTable_;

#else
    defineTemplateTypeNameAndDebugWithName(devicePBiCG<cpuField>, "PBiCG", 0);

    devicelduMatrix<cpuField>::solver::addasymMatrixConstructorToTable<devicePBiCG<cpuField>>
        addcpudevicePBiCGAsymMatrixConstructorToTable_;
#endif
}


// * * * * * * * * * * * * * * * * Constructors  * * * * * * * * * * * * * * //

template<template<class> class deviceField>
Foam::devicePBiCG<deviceField>::devicePBiCG
(
    const word& fieldName,
    const devicelduMatrix<deviceField>& matrix,
    const FieldField<deviceField, scalar>& interfaceBouCoeffs,
    const FieldField<deviceField, scalar>& interfaceIntCoeffs,
    const UPtrList<const devicelduInterfaceField<deviceField>>& interfaces,
    const dictionary& solverControls
)
:
    devicelduMatrix<deviceField>::solver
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

template<template<class> class deviceField>
Foam::solverPerformance Foam::devicePBiCG<deviceField>::solve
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

    label nCells = psi.size();

    deviceField<Foam::scalar> pA(nCells, scalar(0.0));

    deviceField<Foam::scalar> wA(nCells, scalar(0.0));

    // --- Calculate A.psi
    this->matrix_.Amul(wA, psi, this->interfaceBouCoeffs_, this->interfaces_, cmpt);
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

    // --- Calculate   normalisation factor
    scalar normFactor = this->normFactor(psi, source, wA, pA);
    if (isLog3) printf("\t====\t%28s = %23.16e\n", "Normalisation factor", normFactor);

    if ((this->log_ >= 2) || (lduMatrix::debug >= 2))
    {
        Info<< "   Normalisation factor = " << normFactor << endl;
    }

    // --- Calculate normalised residual norm
    scalar rANormL1 = rA.normL1();
    reduce(rANormL1, sumOp<scalar>(), UPstream::msgType(), this->matrix().mesh().openFoamMesh().comm());
    solverPerf.initialResidual() =
        rANormL1/normFactor;
    solverPerf.finalResidual() = solverPerf.initialResidual();
    if (isLog3) printf("\t====\t%28s = %23.16e\n", "SolverPerf.initialResidual()", solverPerf.initialResidual());

    // --- Check convergence, solve if not converged
    if
    (
        this->minIter_ > 0
     || !solverPerf.checkConvergence(this->tolerance_, this->relTol_, this->log_)
    )
    {

        deviceField<Foam::scalar> pT(nCells, scalar(0.0));

        deviceField<Foam::scalar> wT(nCells, scalar(0.0));

        // --- Calculate T.psi
        this->matrix_.Tmul(wT, psi, this->interfaceIntCoeffs_, this->interfaces_, cmpt);

        // --- Calculate initial transpose residual field
        if (isLog3) printf("\t====\t%28s = %23.16e\n", "|source|_L1", L1(source));
        deviceField<Foam::scalar> rT(nCells);
        rT = source;
        rT -= wT;
        if (isLog3) printf("\t====\t%28s = %23.16e\n", "|rT|_L1 (initial)", L1(rT));

        // --- Initial value not used
        scalar wArT = 0;
        if (isLog3) printf("\t====\t%28s = %23.16e\n", "wArT (initial)", wArT);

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
            // --- Store previous wArT
            const scalar wArTold = wArT;

            // --- Precondition residuals
            this->preconPtr_->precondition(wA, rA, cmpt);
            this->preconPtr_->preconditionT(wT, rT, cmpt);
            if (isLog3) printf("\t====\t%28s = %23.16e\n", "|wA|_L1 = |M^-1*rA|_L1", L1(wA));
            if (isLog3) printf("\t====\t%28s = %23.16e\n", "|wT|_L1 = |M^-1*rT|_L1", L1(wT));

            // --- Update search directions:
            wArT = wA.dot(rT);
//            reduce(wArT, sumOp<scalar>(), UPstream::msgType(), this->matrix().mesh().openFoamMesh().comm());
            reduce(wArT, sumOp<scalar>(), UPstream::msgType(), this->matrix().mesh().openFoamMesh().comm());
            if (isLog3) printf("\t====\t%28s = %23.16e\n", "wArT = dot(wA,rA)", wArT);

            if (solverPerf.nIterations() == 0)
            {
                if (isLog3) printf("\t====\tNo beta for the first iteration!\n");
                pA = wA;
                pT = wT;
                if (isLog3) printf("\t====\t%28s = %23.16e\n", "|pA|_L1 = |wA|_L1", L1(wA));
                if (isLog3) printf("\t====\t%28s = %23.16e\n", "|pT|_L1 = |wT|_L1", L1(wT));
            }
            else
            {
                const scalar beta = wArT/wArTold;
                if (isLog3) printf("\t====\t%28s = %23.16e\n", "beta = wArT/wArTold", beta);
                pA.aypx(beta, wA);
                pT.aypx(beta, wT);
                if (isLog3) printf("\t====\t%28s = %23.16e\n", "|pA|_L1 = |wA+beta*pA|_L1", L1(pA));
                if (isLog3) printf("\t====\t%28s = %23.16e\n", "|pT|_L1 = |wT+beta*pT|_L1", L1(pT));
            }


            // --- Update preconditioned residual
            this->matrix_.Amul(wA, pA, this->interfaceBouCoeffs_, this->interfaces_, cmpt);
            if (isLog3) printf("\t====\t%28s = %23.16e\n", "|wA|_L1 = |A*pA|_L1", L1(wA));
            this->matrix_.Tmul(wT, pT, this->interfaceBouCoeffs_, this->interfaces_, cmpt);
            if (isLog3) printf("\t====\t%28s = %23.16e\n", "|wT|_L1 = |A*pT|_L1", L1(wT));

            scalar wApT = wA.dot(pT);
//            reduce(wApT, sumOp<scalar>(), UPstream::msgType(), this->matrix().mesh().openFoamMesh().comm());
            reduce(wApT, sumOp<scalar>(), UPstream::msgType(), this->matrix().mesh().openFoamMesh().comm());
            if (isLog3) printf("\t====\t%28s = %23.16e\n", "wApT = dot(wA,pA)", wApT);

            // --- Test for singularity
            if (solverPerf.checkSingularity(mag(wApT)/normFactor))
            {
                break;
            }


            // --- Update solution and residual:

            const scalar alpha = wArT/wApT;
            if (isLog3) printf("\t====\t%28s = %23.16e\n", "alpha = wArT/wApT", alpha);

            if (isLog3) printf("\t====\t%28s = %23.16e\n", "|psi|_L1 (before update)", L1(psi));
            if (isLog3) printf("\t====\t%28s = %23.16e\n", "|rA|_L1  (before update)", L1(rA));
            psi.axpy(alpha, pA);
            rA.axpy(-alpha, wA);
            rT.axpy(-alpha, wT);
            if (isLog3) printf("\t====\t%28s = %23.16e\n", "|psi|_L1 (after update)", L1(psi));
            if (isLog3) printf("\t====\t%28s = %23.16e\n", "|rA|_L1  (after update)", L1(rA));
            if (isLog3) printf("\t====\t%28s = %23.16e\n", "|rT|_L1  (after update)", L1(rT));

            rANormL1 = rA.normL1();
            reduce(rANormL1, sumOp<scalar>(), UPstream::msgType(), this->matrix().mesh().openFoamMesh().comm());
            solverPerf.finalResidual() = rANormL1/normFactor;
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
template class Foam::devicePBiCG<Foam::cudaField>;
#else
template class Foam::devicePBiCG<Foam::cpuField>;
#endif

// ************************************************************************* //

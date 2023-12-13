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

#include "devicePCG.H"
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
#ifndef have_cuda
    defineTemplateTypeNameAndDebug(devicePCG<cpuField>, 0);

    devicelduMatrix<cpuField>::solver::addsymMatrixConstructorToTable<devicePCG<cpuField>>
        addcpudevicePCGSymMatrixConstructorToTable_;

#else
    defineTemplateTypeNameAndDebug(devicePCG<cudaField>, 0);

    devicelduMatrix<cudaField>::solver::addsymMatrixConstructorToTable<devicePCG<cudaField>>
        addcudadevicePCGSymMatrixConstructorToTable_;
#endif
}


// * * * * * * * * * * * * * * * * Constructors  * * * * * * * * * * * * * * //

template<template<class> class deviceField>
Foam::devicePCG<deviceField>::devicePCG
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
Foam::solverPerformance Foam::devicePCG<deviceField>::solve
(
    deviceField<Foam::scalar>& psi,
    const deviceField<Foam::scalar>& source,
    const direction cmpt
) const
{

    solverPerformance solverPerf;

    label nCells = psi.size();

    // scalar* __restrict__ psiPtr = psi.begin();

    deviceField<Foam::scalar> pA(nCells);
    // scalar* __restrict__ pAPtr = pA.begin();

    deviceField<Foam::scalar> wA(nCells);
    // scalar* __restrict__ wAPtr = wA.begin();

    scalar wArA = solverPerf.great_;
    scalar wArAold = wArA;

    // --- Calculate A.psi
    this->matrix_.Amul(wA, psi); //, interfaceBouCoeffs_, interfaces_, cmpt

    // --- Calculate initial residual field
    deviceField<Foam::scalar> rA(nCells); // deviceField<Foam::scalar> rA(source - wA);
    rA = source;
    rA -= wA;
    // scalar* __restrict__ rAPtr = rA.begin();

    // matrix().setResidualField
    // (
    //     ConstPrecisionAdaptor<scalar, solveScalar>(rA)(),
    //     fieldName_,
    //     true
    // );

    // --- Calculate normalisation factor
    scalar normFactor = this->normFactor(psi, source, wA, pA);

    // if ((this->log_ >= 2) || (lduMatrix::debug >= 2))
    // {
    //     Info<< "   Normalisation factor = " << normFactor << endl;
    // }

    // --- Calculate normalised residual norm
    solverPerf.initialResidual() =
        rA.normL1()/normFactor;
    solverPerf.finalResidual() = solverPerf.initialResidual();

    // --- Check convergence, solve if not converged
    if
    (
        this->minIter_ > 0
     || !solverPerf.checkConvergence(this->tolerance_, this->relTol_, this->log_)
    )
    {
        // --- Select and construct the preconditioner
        // if (!preconPtr_)
        // {
        //     preconPtr_ = lduMatrix::preconditioner::New
        //     (
        //         *this,
        //         controlDict_
        //     );
        // }

        // --- Solver iteration
        do
        {
            // --- Store previous wArA
            wArAold = wArA;

            // --- Precondition residual
            // preconPtr_->precondition(wA, rA, cmpt);
            wA = rA;

            // --- Update search directions:
            wArA = wA.dot(rA);

            if (solverPerf.nIterations() == 0)
            {
                pA = wA;
            }
            else
            {
                const scalar beta = wArA/wArAold;
                pA.aypx(beta, wA);
            }


            // --- Update preconditioned residual
            this->matrix_.Amul(wA, pA); // , interfaceBouCoeffs_, interfaces_, cmpt

            scalar wApA = wA.dot(pA);

            // --- Test for singularity
            if (solverPerf.checkSingularity(mag(wApA)/normFactor)) break;


            // --- Update solution and residual:

            const scalar alpha = wArA/wApA;

            psi.axpy(alpha, pA);
            rA.axpy(-alpha, wA);

            solverPerf.finalResidual() =
                rA.normL1()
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



    return solverPerf;
}

// * * * * * * * * * * * * * Explicit instantiations  * * * * * * * * * * * //

#ifdef have_cuda
template class Foam::devicePCG<Foam::cudaField>;
#else
template class Foam::devicePCG<Foam::cpuField>;
#endif

// ************************************************************************* //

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

#ifdef have_amgx

#include "deviceAmgX.H"
#include "direction.H"
#include "devicelduMatrix.H"
#include "AmgXLinearSolverContext.H"
#include "linearSolverContextTable.H"
#include "AmgXSolver.H"
#ifdef have_cuda
#include "cudaField.H"
#else
#include "cpuField.H"
#endif

// * * * * * * * * * * * * * * Static Data Members * * * * * * * * * * * * * //

namespace Foam
{
#ifndef have_cuda
    defineTemplateTypeNameAndDebugWithName(deviceAmgX<cpuField>, "AmgX", 0);

    devicelduMatrix<cpuField>::solver::addsymMatrixConstructorToTable<deviceAmgX<cpuField>>
        addcpudeviceAmgXSymMatrixConstructorToTable_;

#else
    defineTemplateTypeNameAndDebugWithName(deviceAmgX<cudaField>, "AmgX", 0);

    devicelduMatrix<cudaField>::solver::addsymMatrixConstructorToTable<deviceAmgX<cudaField>>
        addcudadeviceAmgXSymMatrixConstructorToTable_;
#endif
}


// * * * * * * * * * * * * * * * * Constructors  * * * * * * * * * * * * * * //

template<template<class> class deviceField>
Foam::deviceAmgX<deviceField>::deviceAmgX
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
    ),
    eqName_(fieldName)
{}


// * * * * * * * * * * * * * * * Member Functions  * * * * * * * * * * * * * //

template<template<class> class deviceField>
Foam::solverPerformance Foam::deviceAmgX<deviceField>::solve
(
    deviceField<Foam::scalar>& psi,
    const deviceField<Foam::scalar>& source,
    const direction cmpt
) const
{
    solverPerformance solverPerf
    (
        "AmgX", //lduMatrix::preconditioner::getName(controlDict_) + typeName,
        this->fieldName_
    );

    label nCells = psi.size();

    const fvMesh& fvm = dynamicCast<const fvMesh>(this->matrix_.mesh().openFoamMesh().thisDb());

    const linearSolverContextTable<AmgXLinearSolverContext<deviceField>>& contexts =
        linearSolverContextTable<AmgXLinearSolverContext<deviceField>>::New(fvm);

    AmgXLinearSolverContext<deviceField>& ctx = contexts.getContext(eqName_);

    ctx.performance = solverPerf;

    if (!ctx.loaded())
    {
        FatalErrorInFunction
            << "Could not initialize AMGx" << nl << abort(FatalError);
    }

    AmgXSolver<deviceField>& amgx = ctx.amgx;
    deviceCsrMatrix<deviceField>& Amat = ctx.Amat;

    Amat.applyPermutation(this->matrix_);

    label nnz = Amat.values().size();  

    if(!ctx.initialized())
    {
        Info<< "Initializing AmgX Linear Solver " << eqName_ << nl;

        amgx.setOperator(nCells, nnz, Amat);

        Amat.clearAddressing();

        ctx.initialized() = true;
    }
    else
    {
        amgx.updateOperator(nCells, nnz, Amat);
    }
                
    amgx.solve(nCells, psi.data(), source.cdata());

    scalar iNorm = 0.0;
    amgx.getResidual(0, iNorm);
    ctx.performance.initialResidual() = iNorm;

    label nIters = 0;
    amgx.getIters(nIters);
    ctx.performance.nIterations() = nIters;
    
    scalar fNorm = 0.0;
    amgx.getResidual(nIters, fNorm);
    ctx.performance.finalResidual() = fNorm;

    return ctx.performance;
}

// * * * * * * * * * * * * * Explicit instantiations  * * * * * * * * * * * //

#ifdef have_cuda
template class Foam::deviceAmgX<Foam::cudaField>;
#else
template class Foam::deviceAmgX<Foam::cpuField>;
#endif

#endif

// ************************************************************************* //

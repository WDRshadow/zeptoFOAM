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
#include "AmgXLinearSolverContext.H"
#include "linearSolverContextTable.H"
#include "AmgXSolver.H"

//#include "PstreamGlobals.H"
#include "globalIndex.H"

#ifdef have_cuda
#include "cudaField.H"
#include "global.cuh"
#else
#include "cpuField.H"
#endif

// * * * * * * * * * * * * * * Static Data Members * * * * * * * * * * * * * //

namespace Foam
{
    defineTypeNameAndDebug(deviceAmgX, 0);

    devicelduMatrix::solver::addsymMatrixConstructorToTable<deviceAmgX>
        adddeviceAmgXSymMatrixConstructorToTable_;
}


// * * * * * * * * * * * * * * * * Constructors  * * * * * * * * * * * * * * //

Foam::deviceAmgX::deviceAmgX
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

//- construct the matrix for AmgX
template<template<class> class deviceField>
void Foam::deviceAmgX<deviceField>::matrixPermutation
(
    deviceCsrMatrix<deviceField>& csrMatrix,
    label& nRowsGlobal
) const
{
    const lduInterfacePtrsList interfaces(this->matrix_.mesh().openFoamMesh().interfaces()); 

    // Local degrees-of-freedom i.e. number of local rows
    const label nLocalRows = this->matrix_.mesh().nCells();
    label nRowsLocal = nLocalRows;
    nRowsGlobal = returnReduce(nRowsLocal, sumOp<label>());

    // Number of internal faces (connectivity)
    const label nIntFaces = this->matrix_.mesh().nInternalFaces();    

    const globalIndex globalNumbering(nLocalRows);

    const label diagIndexGlobal = globalNumbering.toGlobal(0);
    const label firstLowerInd = this->matrix_.mesh().openFoamMesh().owner()[0]; //lower.cdata()[0];
    label lowOffGlobal = globalNumbering.toGlobal(firstLowerInd) - firstLowerInd;
    const label firstUpperInd = this->matrix_.mesh().openFoamMesh().neighbour()[0]; // upper.cdata()[0];
    label uppOffGlobal = globalNumbering.toGlobal(firstUpperInd) - firstUpperInd;
    
    labelList globalCells
    (
        identity
        (
            globalNumbering.localSize(),
            globalNumbering.localStart()
        )
    );

    // Connections to neighbouring processors
    const label nReq = Pstream::nRequests();

    label nProcValues = 0;

    // Initialise transfer of global cells
    forAll(interfaces, patchi)
    {
        if (interfaces.set(patchi))
        {
            nProcValues += interfaces[patchi].faceCells().size(); //lduAddr.patchAddr(patchi).size();

            interfaces[patchi].initInternalFieldTransfer
            (
                Pstream::commsTypes::nonBlocking,
                globalCells
            );
        }
    }

    if (Pstream::parRun())
    {
        Pstream::waitRequests(nReq);
    }

    deviceField<label> procRows(nProcValues, 0);
    deviceField<label> procCols(nProcValues, 0);
    deviceField<scalar> procVals(nProcValues, Foam::Zero);
    nProcValues = 0;

    forAll(interfaces, patchi)
    {
        if (interfaces.set(patchi))
        {
            // Processor-local values
            const label len = interfaces[patchi].faceCells().size();
            const deviceField<label> faceCells(len, interfaces[patchi].faceCells().cdata());
            const deviceField<scalar>& bCoeffs = this->interfaceBouCoeffs_[patchi];

            labelList nbrCells
            (
                interfaces[patchi].internalFieldTransfer
                (
                    Pstream::commsTypes::nonBlocking,
                    globalCells
                )
            );

            if (faceCells.size() != nbrCells.size())
            {
                FatalErrorInFunction
                    << "Mismatch in interface sizes (AMI?)" << nl
                    << "Have " << faceCells.size() << " != "
                    << nbrCells.size() << nl
                    << exit(FatalError);
            }

            procRows.copy(faceCells, nProcValues, 0);
            procCols.copyIn(nbrCells, len, nProcValues);
            procVals.copy(bCoeffs, nProcValues, 0);

            nProcValues += len;
        }
    }

    procVals.negate();  // Change sign for entire field (see previous note)

    csrMatrix.applyPermutation
    (
        this->matrix_,
        diagIndexGlobal,
        lowOffGlobal,
        uppOffGlobal,
        procRows,
        procCols,
        procVals
    );

    DebugInfo<< "Converted LDU matrix to CSR format" << nl;

}


//- construct the matrix for AmgX
template<template<class> class deviceField>
void Foam::deviceAmgX<deviceField>::matrixValuesPermutation
(
    deviceCsrMatrix<deviceField>& csrMatrix,
    label& nRowsGlobal
) const
{
    const UPtrList<const devicelduInterfaceField<deviceField>>& interfaces = this->interfaces_;

    // Local degrees-of-freedom i.e. number of local rows
    const label nLocalRows = this->matrix_.mesh().nCells();
    label nRowsLocal = nLocalRows;
    nRowsGlobal = returnReduce(nRowsLocal, sumOp<label>());

    //- Number of internal faces (connectivity)
    const label nIntFaces = this->matrix_.mesh().nInternalFaces();    

    //- Connections to neighbouring processors
    const label nReq = Pstream::nRequests();

    label nProcValues = 0;

    // Initialise transfer of global cells
    forAll(interfaces, patchi)
    {
        if (interfaces.set(patchi)) nProcValues += this->interfaceBouCoeffs_[patchi].size();
    }

    if (Pstream::parRun())
    {
        Pstream::waitRequests(nReq);
    }

    deviceField<scalar> procVals(nProcValues, Foam::Zero);
    nProcValues = 0;

    forAll(interfaces, patchi)
    {
        if (interfaces.set(patchi))
        {
            //- Processor-local values
            const deviceField<scalar>& bCoeffs = this->interfaceBouCoeffs_[patchi];
            const label len = bCoeffs.size();

            procVals.copy(bCoeffs, nProcValues, 0);

            nProcValues += len;
        }
    }

    procVals.negate();  // Change sign for entire field (see previous note)

    csrMatrix.applyPermutation
    (
        this->matrix_,
        procVals
    );

    DebugInfo<< "Converted LDU matrix values to CSR format" << nl;

}


//- construct the matrix for AmgX
template<template<class> class deviceField>
void Foam::deviceAmgX<deviceField>::offLoadMatrix
(
    deviceCsrMatrix<deviceField>& csrMatrix
) const
{
    const lduInterfacePtrsList interfaces(this->matrix_.mesh().openFoamMesh().interfaces()); 

    const deviceField<Foam::label>& own = this->matrix_.mesh().owner();
    const deviceField<Foam::label>& neigh = this->matrix_.mesh().neighbour();

    const deviceField<Foam::scalar>& diag = this->matrix_.diag();
    const deviceField<Foam::scalar>& upper = this->matrix_.upper();
    const deviceField<Foam::scalar>& lower = this->matrix_.lower();

    // Local degrees-of-freedom i.e. number of local rows
    const label nrows_ = this->matrix_.mesh().nCells();
    label nRowsLocal = nrows_;
    label nRowsGlobal = returnReduce(nRowsLocal, sumOp<label>());

    Info << "---- Total numbers of rows: " << nRowsGlobal << nl;

    // Number of internal faces (connectivity)
    const label nIntFaces_ = this->matrix_.mesh().nInternalFaces();    

    const globalIndex globalNumbering_(nrows_);

    label diagIndexGlobal = globalNumbering_.toGlobal(0);
    label lowOffGlobal = globalNumbering_.toGlobal(lower.cdata()[0]) - lower.cdata()[0];
    label uppOffGlobal = globalNumbering_.toGlobal(upper.cdata()[0]) - upper.cdata()[0];

    labelList globalCells
    (
        identity
        (
            globalNumbering_.localSize(),
            globalNumbering_.localStart()
        )
    );

    // Connections to neighbouring processors
    const label nReq = Pstream::nRequests();

    label nProcValues = 0;

    // Initialise transfer of global cells
    forAll(interfaces, patchi)
    {
        if (interfaces.set(patchi))
        {
            nProcValues += interfaces[patchi].faceCells().size(); //lduAddr.patchAddr(patchi).size();

            interfaces[patchi].initInternalFieldTransfer
            (
                Pstream::commsTypes::nonBlocking,
                globalCells
            );
        }
    }

    Info << "---- Initialized comunication!" << nl;

    if (Pstream::parRun())
    {
        Pstream::waitRequests(nReq);
    }

    Info << "---- Wait passed! N° extern values = " << nProcValues << nl;

    deviceField<label> procRows(nProcValues, 0);
    deviceField<label> procCols(nProcValues, 0);
    deviceField<scalar> procVals(nProcValues, 0.0);
    nProcValues = 0;

    forAll(interfaces, patchi)
    {
        if (interfaces.set(patchi))
        {
            // Processor-local values
            const label len = interfaces[patchi].faceCells().size();
            const deviceField<label> faceCells(len, interfaces[patchi].faceCells().first());
            const deviceField<scalar>& bCoeffs = this->interfaceBouCoeffs_[patchi];

            Info << "---- Patch specific vector initialized!" << nl;

            labelList nbrCells
            (
                interfaces[patchi].internalFieldTransfer
                (
                    Pstream::commsTypes::nonBlocking,
                    globalCells
                )
            );

            if (faceCells.size() != nbrCells.size())
            {
                FatalErrorInFunction
                    << "Mismatch in interface sizes (AMI?)" << nl
                    << "Have " << faceCells.size() << " != "
                    << nbrCells.size() << nl
                    << exit(FatalError);
            }

            Info << "---- comunication terminated!" << nl;

            // for AMGx: Local rows, Global columns
            /* SubList<label>(procRows, len, nProcValues) = faceCells;
            SubList<label>(procCols, len, nProcValues) = nbrCells;
            SubList<scalar>(procVals, len, nProcValues) = bCoeffs;
            nProcValues += len; */

            Info << "---- N° of face per patch: " << len << nl;

            Info << "---- Size of procRows " << procRows.size() <<nl;
            Info << "---- Size of procCols " << procCols.size() <<nl;
            Info << "---- Size of procVals " << procVals.size() <<nl;
            Info << "---- Size of faceCells " << faceCells.size() <<nl;
            Info << "---- Size of nbrCells " << nbrCells.size() <<nl;
            Info << "---- Size of bCoeffs " << bCoeffs.size() <<nl;

            cudaKernels::printDeviceInteger(procRows.cdata(), procRows.size());

            Info << "------ procRows[2] = "; cudaKernels::printDeviceInteger(procRows.data(), 1);

            //Info << procRows << nl;

            /*for(label i=0; i<len; ++i)
            {
                Info << "------ Element " << nProcValues + i << " to be copied" <<nl;
                Info << "------ faceCells[" << i << "] = "; cudaKernels::printDeviceInteger(faceCells.cdata() + i*sizeof(label), 1);
                Info << "------ procRows[" << nProcValues + i << "] = "; cudaKernels::printDeviceInteger(procRows.cdata() + (nProcValues + i)*sizeof(label), 1);
                procRows.data()[nProcValues + i] = faceCells.cdata()[i];
                Info << "------ Element " << nProcValues + i << " to be copied" <<nl;
                procCols.data()[nProcValues + i] = nbrCells[i];
                Info << "------ Element " << nProcValues + i << " to be copied" <<nl;
                procVals.data()[nProcValues + i] = bCoeffs.cdata()[i];
                Info << "------ Element " << nProcValues + i << " copied" <<nl;
            }*/

            procRows.copy(faceCells, nProcValues, 0);
            procCols.copyIn(nbrCells, len, nProcValues);
            procVals.copy(bCoeffs, nProcValues, 0);

            Info << "---- Copy terminated!" << nl;

            label testVals[] = {1, 2, 3, 4};
            label size = sizeof(testVals) / sizeof(label);
            cudaField<label> srcVect(size);
            srcVect.copyIn(testVals, size);
            cudaField<label> testVect(size*3, 0);
            testVect.copy(srcVect, 2, 0);
            Info << "Test vector: [ " ;
            cudaKernels::printDeviceInteger(testVect.cdata(), size);

            nProcValues += len;
        }
    }

    procVals.negate();  // Change sign for entire field (see previous note)
    
    // Determine the local non-zeros from the internal faces
    label localNonZeroes = nrows_ + 2 * nIntFaces_;

    // Add external non-zeros (communicated halo entries)
    label numberNonZeroes = localNonZeroes + nProcValues;

    /* csrMatrix.applyPermutation
    (
        this->matrix_,
        diagIndexGlobal,
        lowOffGlobal,
        uppOffGlobal,
        nProcValues,
        procRows,
        procCols,
        procVals
    );*/

    // Debug
    Info<< "Offloaded LDU matrix arrays on CUDA device and converted to CSR" << nl;

}


Foam::solverPerformance Foam::deviceAmgX::solve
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

    const linearSolverContextTable<AmgXLinearSolverContext>& contexts =
        linearSolverContextTable<AmgXLinearSolverContext>::New(fvm);

    AmgXLinearSolverContext& ctx = contexts.getContext(eqName_);

    ctx.performance = solverPerf;

    if (!ctx.loaded())
    {
        FatalErrorInFunction
            << "Could not initialize AMGx" << nl << abort(FatalError);
    }

    AmgXSolver& amgx = ctx.amgx;
    deviceCsrMatrix& Amat = ctx.Amat;

    label nGlobalCells;

    if(Pstream::nProcs() == 1)
    {
        nGlobalCells = nCells;
        Amat.applyPermutation(this->matrix_);
    }
    else
    {
        if(!Amat.hasPermutation()) matrixPermutation(Amat, nGlobalCells);
        else matrixValuesPermutation(Amat, nGlobalCells);
    }

    label nnz = Amat.values().size();

    if(!ctx.initialized())
    {
        Info<< "Initializing AmgX Linear Solver " << eqName_ << nl;

        amgx.setOperator(nCells, nGlobalCells, nnz, Amat);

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

#endif

// ************************************************************************* //

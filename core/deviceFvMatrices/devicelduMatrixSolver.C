/*---------------------------------------------------------------------------*\
  =========                 |
  \\      /  F ield         | OpenFOAM: The Open Source CFD Toolbox
   \\    /   O peration     |
    \\  /    A nd           | www.openfoam.com
     \\/     M anipulation  |
-------------------------------------------------------------------------------
    Copyright (C) 2011-2017 OpenFOAM Foundation
    Copyright (C) 2019-2021 OpenCFD Ltd.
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

#include "devicelduMatrix.H"
#include "lduMatrix.H"
#ifdef have_cuda
#include "cudaField.H"
#include "cudalduMatrix.cuh"
#else
#include "cpuField.H"
#include "cpulduMatrix.H"
#endif
#include "kernels.H"



// * * * * * * * * * * * * * * Static Data Members * * * * * * * * * * * * * //

namespace Foam
{
#define makedeviceSymSolver(deviceField)                                                      \
    typedef devicelduMatrix<deviceField>::solver devicelduMatrix##deviceField##solver;        \
    defineTemplateRunTimeSelectionTable(devicelduMatrix##deviceField##solver, symMatrix);

#define makedeviceAsymSolver(deviceField)                                                      \
    typedef devicelduMatrix<deviceField>::solver devicelduMatrix##deviceField##solver;         \
    defineTemplateRunTimeSelectionTable(devicelduMatrix##deviceField##solver, asymMatrix);

#ifndef have_cuda
makedeviceSymSolver(cpuField);
makedeviceAsymSolver(cpuField);

#else
makedeviceSymSolver(cudaField);
makedeviceAsymSolver(cudaField);
#endif
}


// * * * * * * * * * * * * * * * * Constructors  * * * * * * * * * * * * * * //

template<template<class> class deviceField>
Foam::devicelduMatrix<deviceField>::solver::solver
(
    const word& fieldName,
    const devicelduMatrix<deviceField>& matrix,
    // const FieldField<Field, scalar>& interfaceBouCoeffs,
    // const FieldField<Field, scalar>& interfaceIntCoeffs,
    // const lduInterfaceFieldPtrsList& interfaces,
    const dictionary& solverControls
)
:
    fieldName_(fieldName),
    matrix_(matrix),
    // interfaceBouCoeffs_(interfaceBouCoeffs),
    // interfaceIntCoeffs_(interfaceIntCoeffs),
    // interfaces_(interfaces),
    controlDict_(solverControls),

    log_(1),
    minIter_(0),
    maxIter_(lduMatrix::defaultMaxIter),
    // normType_(lduMatrix::normTypes::DEFAULT_NORM),
    tolerance_(lduMatrix::defaultTolerance),
    relTol_(Zero)
    // profiling_("devicelduMatrix<deviceField>::solver." + fieldName)
{
    readControls();
}


// * * * * * * * * * * * * * * * * Selectors * * * * * * * * * * * * * * * * //

template<template<class> class deviceField>
Foam::autoPtr<typename Foam::devicelduMatrix<deviceField>::solver> Foam::devicelduMatrix<deviceField>::solver::New
(
    const word& solverName,
    const word& fieldName,
    const devicelduMatrix<deviceField>& matrix,
    // const FieldField<Field, scalar>& interfaceBouCoeffs,
    // const FieldField<Field, scalar>& interfaceIntCoeffs,
    // const lduInterfaceFieldPtrsList& interfaces,
    const dictionary& solverControls
)
{
    /*if (matrix.diagonal())
    {
        return autoPtr<lduMatrix::solver>
        (
            new diagonalSolver
            (
                fieldName,
                matrix,
                interfaceBouCoeffs,
                interfaceIntCoeffs,
                interfaces,
                solverControls
            )
        );
    }*/
    // else if (matrix.symmetric())
    // {
        word deviceSolverName = "device" + solverName + "<" + deviceField<scalar>::typeName + ">";

        auto* ctorPtr = symMatrixConstructorTable(deviceSolverName);

        if (!ctorPtr)
        {
            FatalIOErrorInLookup
            (
                solverControls,
                "symmetric matrix solver",
                solverName,
                *symMatrixConstructorTablePtr_
            ) << exit(FatalIOError);
        }

        return autoPtr<devicelduMatrix<deviceField>::solver>
        (
            ctorPtr
            (
                fieldName,
                matrix,
                // interfaceBouCoeffs,
                // interfaceIntCoeffs,
                // interfaces,
                solverControls
            )
        );
    // }
    /* else if (matrix.asymmetric())
    {
        auto* ctorPtr = asymMatrixConstructorTable(solverName);

        if (!ctorPtr)
        {
            FatalIOErrorInLookup
            (
                solverControls,
                "asymmetric matrix solver",
                solverName,
                *asymMatrixConstructorTablePtr_
            ) << exit(FatalIOError);
        }

        return autoPtr<lduMatrix::solver>
        (
            ctorPtr
            (
                fieldName,
                matrix,
                interfaceBouCoeffs,
                interfaceIntCoeffs,
                interfaces,
                solverControls
            )
        );
    }*/

    FatalIOErrorInFunction(solverControls)
        << "cannot solve incomplete matrix, "
        "no diagonal or off-diagonal coefficient"
        << exit(FatalIOError);

    return nullptr;
}

template<template<class> class deviceField>
Foam::autoPtr<typename Foam::devicelduMatrix<deviceField>::solver> Foam::devicelduMatrix<deviceField>::solver::New
(
    const word& fieldName,
    const devicelduMatrix<deviceField>& matrix,
    // const FieldField<Field, scalar>& interfaceBouCoeffs,
    // const FieldField<Field, scalar>& interfaceIntCoeffs,
    // const lduInterfaceFieldPtrsList& interfaces,
    const dictionary& solverControls
)
{
    return New
    (
        solverControls.get<word>("solver"),
        fieldName,
        matrix,
        // interfaceBouCoeffs,
        // interfaceIntCoeffs,
        // interfaces,
        solverControls
    );
}


// * * * * * * * * * * * * * * * Member Functions  * * * * * * * * * * * * * //

template<template<class> class deviceField>
void Foam::devicelduMatrix<deviceField>::solver::readControls()
{
    log_ = 1;
    minIter_ = 0;
    maxIter_ = lduMatrix::defaultMaxIter;
    // normType_ = lduMatrix::normTypes::DEFAULT_NORM;
    tolerance_ = lduMatrix::defaultTolerance;
    relTol_ = 0;

    controlDict_.readIfPresent("log", log_);
    // lduMatrix::normTypesNames_.readIfPresent("norm", controlDict_, normType_);
    controlDict_.readIfPresent("minIter", minIter_);
    controlDict_.readIfPresent("maxIter", maxIter_);
    controlDict_.readIfPresent("tolerance", tolerance_);
    controlDict_.readIfPresent("relTol", relTol_);
}

template<template<class> class deviceField>
void Foam::devicelduMatrix<deviceField>::solver::read(const dictionary& solverControls)
{
    controlDict_ = solverControls;
    readControls();
}

//- Return the matrix norm used to normalise the residual for the
//- stopping criterion
template<template<class> class deviceField>
Foam::scalar Foam::devicelduMatrix<deviceField>::solver::normFactor
(
    const deviceField<scalar>& psi,
    const deviceField<scalar>& source,
    const deviceField<scalar>& Apsi,
    deviceField<scalar>& tmpField
) const
{
    // --- Calculate A dot reference value of psi
    matrix_.sumA(tmpField);

    tmpField *= psi.average();

    scalar result = 0;
    deviceField<scalar> temp(1);
    temp.copyIn(&result);
    kernels::computeNormFactor // |Apsi - tmpField| - |source - tmpField|
    (
        psi.size(),
        Apsi.cdata(),
        tmpField.cdata(),
        source.cdata(),
        temp.data()
    );
    deviceSynchronize();
    temp.copyOut(&result);
    return result + solverPerformance::small_;

    // Equivalent at convergence:
    // return 2*gSumMag(source) + solverPerformance::small_;

}

// * * * * * * * * * * * * * Explicit instantiations  * * * * * * * * * * * //

#ifdef have_cuda
template class Foam::devicelduMatrix<Foam::cudaField>::solver;
#else
template class Foam::devicelduMatrix<Foam::cpuField>::solver;
#endif


// ************************************************************************* //

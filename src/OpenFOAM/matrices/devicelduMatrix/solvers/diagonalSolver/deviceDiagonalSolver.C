/*---------------------------------------------------------------------------*\
  =========                 |
  \\      /  F ield         | OpenFOAM: The Open Source CFD Toolbox
   \\    /   O peration     |
    \\  /    A nd           | www.openfoam.com
     \\/     M anipulation  |
-------------------------------------------------------------------------------
    Copyright (C) 2011-2012 OpenFOAM Foundation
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

#include "deviceDiagonalSolver.H"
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
    defineTemplateTypeNameAndDebugWithName(deviceDiagonalSolver<cudaField>, "diagonal", 0);

    devicelduMatrix<cudaField>::solver::addsymMatrixConstructorToTable<deviceDiagonalSolver<cudaField>>
        addcudadeviceDiagonalSolverSymMatrixConstructorToTable_;
#else
    defineTemplateTypeNameAndDebugWithName(deviceDiagonalSolver<cpuField>, "diagonal", 0);

    devicelduMatrix<cpuField>::solver::addsymMatrixConstructorToTable<deviceDiagonalSolver<cpuField>>
        addcpudeviceDiagonalSolverSymMatrixConstructorToTable_;
#endif
}


// * * * * * * * * * * * * * * * * Constructors  * * * * * * * * * * * * * * //

template<template<class> class deviceField>
Foam::deviceDiagonalSolver<deviceField>::deviceDiagonalSolver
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


// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

template<template<class> class deviceField>
Foam::solverPerformance Foam::deviceDiagonalSolver<deviceField>::solve
(
    deviceField<Foam::scalar>& psi,
    const deviceField<Foam::scalar>& source,
    const direction cmpt
) const
{
    // psi = source/matrix_.diag();
    psi =  source;
    psi /= this->matrix_.diag();

    return solverPerformance
    (
        "diagonal", // this->typeName,
        this->fieldName_,
        0,
        0,
        0,
        true,
        false
    );
}

// * * * * * * * * * * * * * Explicit instantiations  * * * * * * * * * * * //

#ifdef have_cuda
template class Foam::deviceDiagonalSolver<Foam::cudaField>;
#else
template class Foam::deviceDiagonalSolver<Foam::cpuField>;
#endif

// ************************************************************************* //

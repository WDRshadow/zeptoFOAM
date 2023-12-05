/*---------------------------------------------------------------------------*\
  =========                 |
  \\      /  F ield         | OpenFOAM: The Open Source CFD Toolbox
   \\    /   O peration     |
    \\  /    A nd           | www.openfoam.com
     \\/     M anipulation  |
-------------------------------------------------------------------------------
    Copyright (C) 2011-2017 OpenFOAM Foundation
    Copyright (C) 2016-2022 OpenCFD Ltd.
    Copyright (C) 2022-2023 Cineca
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

#include "deviceFvMatrix.H"
#ifndef have_cuda
#include "cpuField.H"
#else
#include "cudaField.H"
#endif

// * * * * * * * * * * * * * * * * Constructors  * * * * * * * * * * * * * * //

template<template<class> class deviceField, class Type>
Foam::deviceFvMatrix<deviceField, Type>::deviceFvMatrix
(
    const deviceVolumeField<deviceField, Type>& psi,
    const dimensionSet&                         ds
)
:
    Foam::devicelduMatrix<deviceField>::devicelduMatrix(psi.mesh()),
    psi_(psi),
    dimensions_(ds),
    source_(psi.internalField().size(), Zero)
{
    Info << "deviceFvMatrix::constructor I" << nl;
}

template<template<class> class deviceField, class Type>
Foam::deviceFvMatrix<deviceField, Type>::deviceFvMatrix
(
    const deviceFvMatrix<deviceField, Type>& mat
)
:
    Foam::devicelduMatrix<deviceField>::devicelduMatrix(mat.psi_.mesh()),
    psi_(mat.psi_),
    dimensions_(mat.dimensions_),
    source_(mat.source_)
{
    Info << "deviceFvMatrix::constructor II" << nl;
}

template<template<class> class deviceField, class Type>
Foam::deviceFvMatrix<deviceField, Type>::deviceFvMatrix
(
    const tmp<deviceFvMatrix<deviceField, Type>>& tmat
)
:
    Foam::devicelduMatrix<deviceField>::devicelduMatrix(tmat.constCast(), tmat.movable()),
    psi_(tmat().psi_),
    dimensions_(tmat().dimensions_),
    source_(tmat.constCast().source_, tmat.movable())
{
    Info << "deviceFvMatrix::constructor III" << nl;
}

// * * * * * * * * * * * * * * * Destructor * * * * * * * * * * * * * * * * * //

template<template<class> class deviceField, class Type>
Foam::deviceFvMatrix<deviceField, Type>::~deviceFvMatrix()
{
}

// * * * * * * * * * * * * * * Member functions  * * * * * * * * * * * * * * * //

template<template<class> class deviceField, class Type>
Foam::SolverPerformance<Type> Foam::deviceFvMatrix<deviceField, Type>::solve(const dictionary& solverControls)
{
    Info << "Running segregated solver..." << nl;

    SolverPerformance<Type> solverPerfVec
    (
        "fvMatrix<Type>::solveSegregated",
        psi_.name()
    );

    for (direction cmpt=0; cmpt<pTraits<Type>::nComponents; ++cmpt)
    {
        solverPerformance solverPerf;

        deviceField<scalar> psiCmpt(psi_.internalField().component(cmpt).ref());
        deviceField<scalar> sourceCmpt(source_.component(cmpt).ref());

        // Solver call
        solverPerf = devicelduMatrix<deviceField>::solver::New
        (
            psi_.name() + pTraits<Type>::componentNames[cmpt],
            *this,
            solverControls
        )->solve(psiCmpt, sourceCmpt, cmpt);
    }

    return solverPerfVec;
}

template<template<class> class deviceField, class Type>
Foam::SolverPerformance<Type> Foam::deviceFvMatrix<deviceField, Type>::solve()
{
    return this->solve(solverDict());
}


template<template<class> class deviceField, class Type>
const Foam::dictionary& Foam::deviceFvMatrix<deviceField, Type>::solverDict() const
{
    return psi_.volumeField().mesh().solverDict
    (
        psi_.volumeField().select
        (
            psi_.volumeField().mesh().data::template getOrDefault<bool>
            ("finalIteration", false)
        )
    );
}


// * * * * * * * * * * * * * * * Global Operators  * * * * * * * * * * * * * //

template<template<class> class deviceField, class Type>
Foam::tmp<Foam::deviceFvMatrix<deviceField, Type>> Foam::operator+
(
    const tmp<deviceFvMatrix<deviceField, Type>>& tA,
    const tmp<deviceFvMatrix<deviceField, Type>>& tB
)
{
    // checkMethod(tA(), tB(), "+");
    tmp<deviceFvMatrix<deviceField, Type>> tC(tA);
    // tC.ref() += tB();
    // tB.clear();
    return tC;
}

template<template<class> class deviceField, class Type>
Foam::tmp<Foam::deviceFvMatrix<deviceField, Type>> Foam::operator-
(
    const tmp<deviceFvMatrix<deviceField, Type>>& tA,
    const tmp<deviceFvMatrix<deviceField, Type>>& tB
)
{
    // checkMethod(tA(), tB(), "+");
    tmp<deviceFvMatrix<deviceField, Type>> tC(tA);
    // tC.ref() += tB();
    // tB.clear();
    return tC;
}


// * * * * * * * * * * * *  Explicit Instantation  * * * * * * * * * * * * * //

#ifdef have_cuda
template class Foam::deviceFvMatrix<Foam::cudaField, Foam::scalar>;
template class Foam::deviceFvMatrix<Foam::cudaField, Foam::vector>;

template Foam::tmp<Foam::deviceFvMatrix<Foam::cudaField, Foam::scalar>> Foam::operator+
(
    const Foam::tmp<Foam::deviceFvMatrix<Foam::cudaField, Foam::scalar>>& tA,
    const Foam::tmp<Foam::deviceFvMatrix<Foam::cudaField, Foam::scalar>>& tB
);
template Foam::tmp<Foam::deviceFvMatrix<Foam::cudaField, Foam::scalar>> Foam::operator-
(
    const Foam::tmp<Foam::deviceFvMatrix<Foam::cudaField, Foam::scalar>>& tA,
    const Foam::tmp<Foam::deviceFvMatrix<Foam::cudaField, Foam::scalar>>& tB
);

template Foam::tmp<Foam::deviceFvMatrix<Foam::cudaField, Foam::vector>> Foam::operator+
(
    const Foam::tmp<Foam::deviceFvMatrix<Foam::cudaField, Foam::vector>>& tA,
    const Foam::tmp<Foam::deviceFvMatrix<Foam::cudaField, Foam::vector>>& tB
);
template Foam::tmp<Foam::deviceFvMatrix<Foam::cudaField, Foam::vector>> Foam::operator-
(
    const Foam::tmp<Foam::deviceFvMatrix<Foam::cudaField, Foam::vector>>& tA,
    const Foam::tmp<Foam::deviceFvMatrix<Foam::cudaField, Foam::vector>>& tB
);
#else
template class Foam::deviceFvMatrix<Foam::cpuField, Foam::scalar>;
template class Foam::deviceFvMatrix<Foam::cpuField, Foam::vector>;

template Foam::tmp<Foam::deviceFvMatrix<Foam::cpuField, Foam::scalar>> Foam::operator+
(
    const Foam::tmp<Foam::deviceFvMatrix<Foam::cpuField, Foam::scalar>>& tA,
    const Foam::tmp<Foam::deviceFvMatrix<Foam::cpuField, Foam::scalar>>& tB
);
template Foam::tmp<Foam::deviceFvMatrix<Foam::cpuField, Foam::scalar>> Foam::operator-
(
    const Foam::tmp<Foam::deviceFvMatrix<Foam::cpuField, Foam::scalar>>& tA,
    const Foam::tmp<Foam::deviceFvMatrix<Foam::cpuField, Foam::scalar>>& tB
);
template Foam::tmp<Foam::deviceFvMatrix<Foam::cpuField, Foam::vector>> Foam::operator+
(
    const Foam::tmp<Foam::deviceFvMatrix<Foam::cpuField, Foam::vector>>& tA,
    const Foam::tmp<Foam::deviceFvMatrix<Foam::cpuField, Foam::vector>>& tB
);
template Foam::tmp<Foam::deviceFvMatrix<Foam::cpuField, Foam::vector>> Foam::operator-
(
    const Foam::tmp<Foam::deviceFvMatrix<Foam::cpuField, Foam::vector>>& tA,
    const Foam::tmp<Foam::deviceFvMatrix<Foam::cpuField, Foam::vector>>& tB
);
#endif


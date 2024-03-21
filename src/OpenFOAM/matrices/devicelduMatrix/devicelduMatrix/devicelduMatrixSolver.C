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

#include "lduMatrix.H"
#include "devicelduMatrix.H"
#include "deviceDiagonalSolver.H"
#include "kernels.H"


// * * * * * * * * * * * * * * Static Data Members * * * * * * * * * * * * * //

namespace Foam
{

defineRunTimeSelectionTable(devicelduMatrix::solver, symMatrix);
defineRunTimeSelectionTable(devicelduMatrix::solver, asymMatrix);

}


// * * * * * * * * * * * * * * * * Constructors  * * * * * * * * * * * * * * //

Foam::devicelduMatrix::solver::solver
(
    const word& fieldName,
    const devicelduMatrix& matrix,
    const FieldField<deviceField, scalar>& interfaceBouCoeffs,
    const FieldField<deviceField, scalar>& interfaceIntCoeffs,
    const UPtrList<const devicelduInterfaceField<deviceField>>& interfaces,
    const dictionary& solverControls
)
:
    fieldName_(fieldName),
    matrix_(matrix),
    interfaceBouCoeffs_(interfaceBouCoeffs),
    interfaceIntCoeffs_(interfaceIntCoeffs),
    interfaces_(interfaces),
    controlDict_(solverControls),

    log_(1),
    minIter_(0),
    maxIter_(lduMatrix::defaultMaxIter),
    // normType_(lduMatrix::normTypes::DEFAULT_NORM),
    tolerance_(lduMatrix::defaultTolerance),
    relTol_(Zero)
    // profiling_("devicelduMatrix::solver." + fieldName)
{
    readControls();
}


// * * * * * * * * * * * * * * * * Selectors * * * * * * * * * * * * * * * * //

Foam::autoPtr<typename Foam::devicelduMatrix::solver> Foam::devicelduMatrix::solver::New
(
    const word& solverName,
    const word& fieldName,
    const devicelduMatrix& matrix,
    const FieldField<deviceField, scalar>& interfaceBouCoeffs,
    const FieldField<deviceField, scalar>& interfaceIntCoeffs,
    const UPtrList<const devicelduInterfaceField<deviceField>>& interfaces,
    const dictionary& solverControls
)
{
    if (matrix.diagonal())
    {
        return autoPtr<devicelduMatrix::solver>
        (
            new deviceDiagonalSolver
            (
                fieldName,
                matrix,
                interfaceBouCoeffs,
                interfaceIntCoeffs,
                interfaces,
                solverControls
            )
        );
    }
    else if (matrix.symmetric())
    {
        auto* ctorPtr = symMatrixConstructorTable(solverName);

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

        return autoPtr<devicelduMatrix::solver>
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
    }
    else if (matrix.asymmetric())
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

        return autoPtr<devicelduMatrix::solver>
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
    }

    FatalIOErrorInFunction(solverControls)
        << "cannot solve incomplete matrix, "
        "no diagonal or off-diagonal coefficient"
        << exit(FatalIOError);

    return nullptr;
}

Foam::autoPtr<typename Foam::devicelduMatrix::solver> Foam::devicelduMatrix::solver::New
(
    const word& fieldName,
    const devicelduMatrix& matrix,
    const FieldField<deviceField, scalar>& interfaceBouCoeffs,
    const FieldField<deviceField, scalar>& interfaceIntCoeffs,
    const UPtrList<const devicelduInterfaceField<deviceField>>& interfaces,
    const dictionary& solverControls
)
{
    return New
    (
        solverControls.get<word>("solver"),
        fieldName,
        matrix,
        interfaceBouCoeffs,
        interfaceIntCoeffs,
        interfaces,
        solverControls
    );
}


// * * * * * * * * * * * * * * * Member Functions  * * * * * * * * * * * * * //

void Foam::devicelduMatrix::solver::readControls()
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

void Foam::devicelduMatrix::solver::read(const dictionary& solverControls)
{
    controlDict_ = solverControls;
    readControls();
}

// ************************************************************************* //

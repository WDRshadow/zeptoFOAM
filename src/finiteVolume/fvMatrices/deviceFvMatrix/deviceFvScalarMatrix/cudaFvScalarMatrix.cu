/*---------------------------------------------------------------------------*\
  =========                 |
  \\      /  F ield         | OpenFOAM: The Open Source CFD Toolbox
   \\    /   O peration     |
    \\  /    A nd           | www.openfoam.com
     \\/     M anipulation  |
-------------------------------------------------------------------------------
    Copyright (C) 2011-2017 OpenFOAM Foundation
    Copyright (C) 2016-2023 OpenCFD Ltd.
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

#include "kernels.H"
#include "deviceField.H"
#include "deviceFvMatrix.H"
#include "global.cuh"

// * * * * * * * * * * * * * * * Member Functions  * * * * * * * * * * * * * //

template<>
Foam::solverPerformance Foam::deviceFvMatrix<Foam::cudaField,Foam::scalar>::solve
(
    const Foam::dictionary& solverControls
)
{

    const int logLevel =
        solverControls.getOrDefault<int>
        (
            "log",
            solverPerformance::debug
        );

    auto& psi = const_cast<deviceVolumeField<cudaField, scalar>&>(psi_);

    cudaField<scalar> saveDiag(diag());
    addBoundaryDiag(diag(), 0);

    cudaField<scalar> totalSource(source());
    addBoundarySource(totalSource, false);

    UPtrList<const devicelduInterfaceField<cudaField>> interfaces;
    interfaces = psi_.boundaryField().scalarInterfaces();

        //Info << "zepto scalar SOURCE final " << totalSource << endl;
        //Info << "zepto scalar PSI " << psi.internalField() << endl;
        //Info << "zepto scalar bouCoeffs " << boundaryCoeffs_ << endl;
        //Info << "zepto scalar intCoeffs " << internalCoeffs_ << endl;
        //Info << "zepto diag " << this->diag() << endl;
        //Info << "zepto upper " << this->upper() << endl;
    // Solver call
    solverPerformance solverPerf = devicelduMatrix<cudaField>::solver::New
    (
        psi.name(),
        *this,
        boundaryCoeffs_,
        internalCoeffs_,
        interfaces,
        solverControls
    )->solve(psi.internalField(), totalSource);

    if (logLevel)
    {
        solverPerf.print(Info.masterStream(this->psi_.mesh().openFoamMesh().comm()));
    }

    this->diag() = saveDiag;
    psi.correctBoundaryConditions();

    return solverPerf;
}



// ************************************************************************* //

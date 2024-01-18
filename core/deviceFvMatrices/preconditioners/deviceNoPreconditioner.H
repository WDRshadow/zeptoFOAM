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

Class
    Foam::deviceNoPreconditioner

Group
    grpLduMatrixPreconditioners

Description
    Null preconditioner for both symmetric and asymmetric matrices, device
    version.

SourceFiles
    deviceNoPreconditioner.C

\*---------------------------------------------------------------------------*/

#ifndef deviceNoPreconditioner_H
#define deviceNoPreconditioner_H

#include "direction.H"
#include "devicelduMatrix.H"
#ifdef have_cuda
#include "cudaField.H"
#else
#include "cpuField.H"
#endif

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

namespace Foam
{

/*---------------------------------------------------------------------------*\
                           Class deviceNoPreconditioner Declaration
\*---------------------------------------------------------------------------*/

template<template<class> class deviceField>
class deviceNoPreconditioner
:
    public devicelduMatrix<deviceField>::preconditioner
{
    // Private Member Functions

        //- No copy construct
        deviceNoPreconditioner(const deviceNoPreconditioner&) = delete;

        //- No copy assignment
        void operator=(const deviceNoPreconditioner&) = delete;


public:

    //- Runtime type information
    TypeName("none");


    // Constructors

        //- Construct from matrix components and preconditioner solver controls
        deviceNoPreconditioner
        (
            const typename devicelduMatrix<deviceField>::solver&,
            const dictionary& solverControlsUnused
        );


    //- Destructor
    virtual ~deviceNoPreconditioner() = default;


    // Member Functions

        //- Return wA the preconditioned form of residual rA
        virtual void precondition
        (
            deviceField<scalar>& wA,
            const deviceField<scalar>& rA,
            const direction cmpt=0
        ) const;

        //- Return wT the transpose-matrix preconditioned form of residual rT.
        virtual void preconditionT
        (
            deviceField<scalar>& wT,
            const deviceField<scalar>& rT,
            const direction cmpt=0
        ) const
        {
            return precondition(wT, rT, cmpt);
        }
};


// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

} // End namespace Foam

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

#endif

// ************************************************************************* //


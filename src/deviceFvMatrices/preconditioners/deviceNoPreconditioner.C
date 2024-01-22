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

#include "deviceNoPreconditioner.H"

// * * * * * * * * * * * * * * Static Data Members * * * * * * * * * * * * * //

namespace Foam
{
#ifdef have_cuda
    defineTemplateTypeNameAndDebugWithName(deviceNoPreconditioner<cudaField>, "none", 0);

    devicelduMatrix<cudaField>::preconditioner::
        addsymMatrixConstructorToTable<deviceNoPreconditioner<cudaField>>
        addcudadeviceNoPreconditionerSymMatrixConstructorToTable_;

   devicelduMatrix<cudaField>::preconditioner::
        addasymMatrixConstructorToTable<deviceNoPreconditioner<cudaField>>
        addcudadeviceNoPreconditionerAsymMatrixConstructorToTable_;
#else
    defineTemplateTypeNameAndDebugWithName(deviceNoPreconditioner<cpuField>, "none", 0);

    devicelduMatrix<cpuField>::preconditioner::
        addsymMatrixConstructorToTable<deviceNoPreconditioner<cpuField>>
        addcpudeviceNoPreconditionerSymMatrixConstructorToTable_;

    devicelduMatrix<cpuField>::preconditioner::
        addasymMatrixConstructorToTable<deviceNoPreconditioner<cpuField>>
        addcpudeviceNoPreconditionerAsymMatrixConstructorToTable_;
#endif
}


// * * * * * * * * * * * * * * * * Constructors  * * * * * * * * * * * * * * //

template<template<class> class deviceField>
Foam::deviceNoPreconditioner<deviceField>::deviceNoPreconditioner
(
    const typename devicelduMatrix<deviceField>::solver& sol,
    const dictionary&
)
:
    devicelduMatrix<deviceField>::preconditioner(sol)
{}


// * * * * * * * * * * * * * * * Member Functions  * * * * * * * * * * * * * //

template<template<class> class deviceField>
void Foam::deviceNoPreconditioner<deviceField>::precondition
(
    deviceField<scalar>& wA,
    const deviceField<scalar>& rA,
    const direction
) const
{
    wA = rA;
}

// * * * * * * * * * * * *  Explicit instantiations * * * * * * * * * * * *  //

#ifdef have_cuda
template class Foam::deviceNoPreconditioner<Foam::cudaField>;
#else
template class Foam::deviceNoPreconditioner<Foam::cpuField>;
#endif

// ************************************************************************* //

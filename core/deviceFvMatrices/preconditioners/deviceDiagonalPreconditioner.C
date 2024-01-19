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

#include "deviceDiagonalPreconditioner.H"

// * * * * * * * * * * * * * * Static Data Members * * * * * * * * * * * * * //

namespace Foam
{

#ifdef have_cuda
    defineTemplateTypeNameAndDebugWithName(deviceDiagonalPreconditioner<cudaField>, "devicediagonalPreconditioner<cudaField>", 0);

    devicelduMatrix<cudaField>::preconditioner::
        addsymMatrixConstructorToTable<deviceDiagonalPreconditioner<cudaField>>
        addcudadeviceDiagonalPreconditionerSymMatrixConstructorToTable_;

   devicelduMatrix<cudaField>::preconditioner::
        addasymMatrixConstructorToTable<deviceDiagonalPreconditioner<cudaField>>
        addcudadeviceDiagonalPreconditionerAsymMatrixConstructorToTable_;
#else
    defineTemplateTypeNameAndDebugWithName(deviceDiagonalPreconditioner<cpuField>, "devicediagonalPreconditioner<cpuField>", 0);

    devicelduMatrix<cpuField>::preconditioner::
        addsymMatrixConstructorToTable<deviceDiagonalPreconditioner<cpuField>>
        addcpudeviceDiagonalPreconditionerSymMatrixConstructorToTable_;

    devicelduMatrix<cpuField>::preconditioner::
        addasymMatrixConstructorToTable<deviceDiagonalPreconditioner<cpuField>>
        addcpudeviceDiagonalPreconditionerAsymMatrixConstructorToTable_;
#endif

}


// * * * * * * * * * * * * * * * * Constructors  * * * * * * * * * * * * * * //

template <template<class> class deviceField>
Foam::deviceDiagonalPreconditioner<deviceField>::deviceDiagonalPreconditioner
(
    const typename devicelduMatrix<deviceField>::solver& sol,
    const dictionary&
)
:
    devicelduMatrix<deviceField>::preconditioner(sol),
    rD(sol.matrix().diag().size(), 1.0)
{
    // Generate reciprocal diagonal
    rD /= sol.matrix().diag();
}


// * * * * * * * * * * * * * * * Member Functions  * * * * * * * * * * * * * //

template <template<class> class deviceField>
void Foam::deviceDiagonalPreconditioner<deviceField>::precondition
(
    deviceField<scalar>& wA,
    const deviceField<scalar>& rA,
    const direction
) const
{
    wA = rA;
    wA *= rD;
}

// * * * * * * * * * * * *  Explicit instantiations * * * * * * * * * * * *  //

#ifdef have_cuda
template class Foam::deviceDiagonalPreconditioner<Foam::cudaField>;
#else
template class Foam::deviceDiagonalPreconditioner<Foam::cpuField>;
#endif

// ************************************************************************* //

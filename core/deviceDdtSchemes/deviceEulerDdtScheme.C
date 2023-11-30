/*---------------------------------------------------------------------------* \
  =========                 |
  \\      /  F ield         | OpenFOAM: The Open Source CFD Toolbox
   \\    /   O peration     |
    \\  /    A nd           | www.openfoam.com
     \\/     M anipulation  |
-------------------------------------------------------------------------------
    Copyright (C) 2011-2018 OpenFOAM Foundation
    Copyright (C) 2023 OpenCFD Ltd.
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

#include "deviceEulerDdtScheme.H"
#include "deviceFvMatrix.H"
#include "deviceVolumeField.H"
#include "kernels.H"
#ifdef have_cuda
#include "cudaDdtSchemes.cuh"
#else
#include "cpuDdtSchemes.H"
#endif



// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

namespace Foam
{

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

namespace fv
{

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

template<template<class> class deviceField, class Type>
tmp<deviceFvMatrix<deviceField, Type>>
deviceEulerDdtScheme<deviceField, Type>::fvmDdt
(
    const deviceVolumeField<deviceField, Type>& vf
)
{
    tmp<deviceFvMatrix<deviceField, Type>> tfvm
    (
        new deviceFvMatrix<deviceField, Type>
        (
            vf,
            dimensionSet(0, 0, -2, 0, 0)
        )
    );

    deviceFvMatrix<deviceField, Type>& fvm = tfvm.ref();

    scalar rDeltaT = 1.0/mesh().time().deltaTValue();

    const label nComps = sizeof(Type)/sizeof(scalar);

    // missing old time field
    // missing old time cell volumes if the mesh is moving
    kernels::fvmDdt_internalCells<nComps>
    (
        vf.mesh().nCells(),
        rDeltaT,
        vf.mesh().cellVolumes().cdata(),
        (const double*) vf.internalField().cdata(), // vf.oldTime().internalField().cdata(), // vf_old
        fvm.diag().data(),
        (double*) fvm.source().data()
    );

    return tfvm;
}


// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

} // End namespace fv

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

} // End namespace Foam


// * * * * * * * * * * * *  Explicit Instantation  * * * * * * * * * * * * * //

template class Foam::fv::deviceEulerDdtScheme<Foam::cpuField, Foam::scalar>;
template class Foam::fv::deviceEulerDdtScheme<Foam::cpuField, Foam::vector>;

#ifdef have_cuda
template class Foam::fv::deviceEulerDdtScheme<Foam::cudaField, Foam::scalar>;
template class Foam::fv::deviceEulerDdtScheme<Foam::cudaField, Foam::vector>;
#endif


// ************************************************************************* //

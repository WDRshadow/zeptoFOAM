/*---------------------------------------------------------------------------*\
  =========                 |
  \\      /  F ield         | OpenFOAM: The Open Source CFD Toolbox
   \\    /   O peration     |
    \\  /    A nd           | www.openfoam.com
     \\/     M anipulation  |
-------------------------------------------------------------------------------
    Copyright (C) 2011-2016 OpenFOAM Foundation
    Copyright (C) 2017-2022 OpenCFD Ltd.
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

#include "devicelduInterfaceField.H"

// * * * * * * * * * * * * * * * Constructors  * * * * * * * * * * * * * * * //

template <template<class> class deviceField>
Foam::devicelduInterfaceField<deviceField>::devicelduInterfaceField()
:
    updatedMatrix_(false)
        {}
// * * * * * * * * * * * *  Public Member Functions * * * * * * * * * * * *  //
// * * * * * * * * * * * * Private Member Functions  * * * * * * * * * * * * //
// * * * * * * * * * * * * * Non-member functions  * * * * * * * * * * * * * //

// * * * * * * * * * * * *  Explicit instantiations * * * * * * * * * * * *  //

#ifdef have_cuda
template class Foam::devicelduInterfaceField<Foam::cudaField>;
#else
template class Foam::devicelduInterfaceField<Foam::cpuField>;
#endif
//template void Foam::devicelduInterfaceField<Foam::cpuField>::initInterfaceMatrixUpdate
//(
//    cpuField<scalar>& result,
//    const bool add,
//    //const lduAddressing& lduAddr,
//    const label patchId,
//    const cpuField<scalar>& psiInternal,
//    const cpuField<scalar>& coeffs,
//    const direction cmpt,
//    const Pstream::commsTypes commsType
//) const;
//
//template void Foam::devicelduInterfaceField<Foam::cpuField>::updateInterfaceMatrix
//(
//    cpuField<scalar>& result,
//    const bool add,
//    //const lduAddressing& lduAddr,
//    const label patchId,
//    const cpuField<scalar>& psiInternal,
//    const cpuField<scalar>& coeffs,
//    const direction cmpt,
//    const Pstream::commsTypes commsType
//) const;

// ************************************************************************* //

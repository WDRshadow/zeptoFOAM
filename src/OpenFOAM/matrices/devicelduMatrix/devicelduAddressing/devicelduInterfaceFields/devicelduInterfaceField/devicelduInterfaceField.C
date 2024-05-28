/*---------------------------------------------------------------------------*\
-------------------------------------------------------------------------------
    Copyright (C) 2023-2024 CINECA
    Copyright (C) 2011-2012 OpenFOAM Foundation
-------------------------------------------------------------------------------
License
    This file is part of zeptoFOAM.

    zeptoFOAM is free software: you can redistribute it and/or modify
    it under the terms of the GNU General Public License as published by
    the Free Software Foundation, either version 3 of the License, or
    (at your option) any later version.

    zeptoFOAM is distributed in the hope that it will be useful, but
    WITHOUT ANY WARRANTY; without even the implied warranty of MERCHANTABILITY
    or FITNESS FOR A PARTICULAR PURPOSE.  See the GNU General Public License
    for more details.

    You should have received a copy of the GNU General Public License
    along with zeptoFOAM.
    If not, see <http://www.gnu.org/licenses/>.

\*---------------------------------------------------------------------------*/

#include "devicelduInterfaceField.H"

// * * * * * * * * * * * * * * * Constructors  * * * * * * * * * * * * * * * //

Foam::devicelduInterfaceField::devicelduInterfaceField()
:
    updatedMatrix_(false)
{}

// * * * * * * * * * * * *  Public Member Functions * * * * * * * * * * * *  //
// * * * * * * * * * * * * Private Member Functions  * * * * * * * * * * * * //
// * * * * * * * * * * * * * Non-member functions  * * * * * * * * * * * * * //

// * * * * * * * * * * * *  Explicit instantiations * * * * * * * * * * * *  //

//template void Foam::devicelduInterfaceField::initInterfaceMatrixUpdate
//(
//    deviceField<scalar>& result,
//    const bool add,
//    //const lduAddressing& lduAddr,
//    const label patchi,
//    const deviceField<scalar>& psiInternal,
//    const deviceField<scalar>& coeffs,
//    const direction cmpt,
//    const Pstream::commsTypes commsType
//) const;
//
//template void Foam::devicelduInterfaceField::updateInterfaceMatrix
//(
//    deviceField<scalar>& result,
//    const bool add,
//    //const lduAddressing& lduAddr,
//    const label patchi,
//    const deviceField<scalar>& psiInternal,
//    const deviceField<scalar>& coeffs,
//    const direction cmpt,
//    const Pstream::commsTypes commsType
//) const;

// ************************************************************************* //

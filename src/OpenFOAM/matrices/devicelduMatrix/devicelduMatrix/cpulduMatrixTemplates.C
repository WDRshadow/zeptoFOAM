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

#include "devicelduMatrix.H"
#include "deviceField.H"
#include "kernels.H"

// * * * * * * * * * * * *  Public Member Functions * * * * * * * * * * * *  //

template<template<class> class deviceField>
template<class Type>
Foam::tmp<deviceField<Type>>
Foam::devicelduMatrix<deviceField>::H(const deviceField<Type>& psi) const
{
    tmp<deviceField<Type>> tHpsi
    (
        new deviceField<Type>(this->mesh().nInternalFaces(), Zero)
    );

    if (this->lowerPtr_ || this->upperPtr_)
    {
        Type* __restrict__ HpsiPtr = tHpsi.ref().data();
        const Type* __restrict__ psiPtr = psi.cdata();
        const label* __restrict__ uPtr = this->mesh().neighbour().cdata(); // lduAddr().upperAddr().begin();
        const label* __restrict__ lPtr = this->mesh().owner().cdata(); // lduAddr().lowerAddr().begin();
        const scalar* __restrict__ lowerPtr = this->lower().cdata();
        const scalar* __restrict__ upperPtr = this->upper().cdata();
        const label nInternalFaces = this->mesh().nInternalFaces();

        for (label facei=0; facei<nInternalFaces; facei++)
        {
            HpsiPtr[uPtr[facei]] -= lowerPtr[facei]*psiPtr[lPtr[facei]];
            HpsiPtr[lPtr[facei]] -= upperPtr[facei]*psiPtr[uPtr[facei]];
        }
    }

    return tHpsi;
}

template<template<class> class deviceField>
template<class Type>
Foam::tmp<deviceField<Type>>
Foam::devicelduMatrix<deviceField>::faceH(const deviceField<Type>& psi) const
{
    if (this->lowerPtr_ || this->upperPtr_)
    {
        const Type* __restrict__ psiPtr = psi.cdata();

        const label* __restrict__ uPtr = this->mesh().neighbour().cdata();
        const label* __restrict__ lPtr = this->mesh().owner().cdata();

        const scalar* __restrict__ lowerPtr = this->lower().cdata();
        const scalar* __restrict__ upperPtr = this->upper().cdata();

        const label nInternalFaces = this->mesh().nInternalFaces();
        tmp<deviceField<Type>> tfaceHpsi
        (
            new deviceField<Type>(this->mesh().nInternalFaces(), Zero)
        );

        Type* __restrict__ faceHpsiPtr = tfaceHpsi.ref().data();

        for (label facei=0; facei<nInternalFaces; ++facei)
        {
            faceHpsiPtr[facei] =
                upperPtr[facei]*psiPtr[uPtr[facei]]
              - lowerPtr[facei]*psiPtr[lPtr[facei]];
        }

        return tfaceHpsi;
    }

    FatalErrorInFunction
        << "Cannot calculate faceH"
           " the matrix does not have any off-diagonal coefficients."
        << exit(FatalError);

    return nullptr;
}


template<template<class> class deviceField>
template<class Type>
Foam::tmp<deviceField<Type>>
Foam::devicelduMatrix<deviceField>::faceH(const tmp<deviceField<Type>>& tpsi) const
{
    tmp<deviceField<Type>> tfaceHpsi(faceH(tpsi()));
    tpsi.clear();
    return tfaceHpsi;
}


// * * * * * * * * * * * *  Explicit instantiations * * * * * * * * * * * *  //

template Foam::tmp<Foam::cpuField<Foam::scalar>>
Foam::devicelduMatrix<Foam::cpuField>::H
(
    const cpuField<scalar>& psi
) const;

template Foam::tmp<Foam::cpuField<Foam::vector>>
Foam::devicelduMatrix<Foam::cpuField>::H
(
    const cpuField<vector>& psi
) const;

template Foam::tmp<Foam::cpuField<Foam::scalar>>
Foam::devicelduMatrix<Foam::cpuField>::faceH
(
    const cpuField<scalar>& psi
) const;

template Foam::tmp<Foam::cpuField<Foam::vector>>
Foam::devicelduMatrix<Foam::cpuField>::faceH
(
    const cpuField<vector>& psi
) const;

template Foam::tmp<Foam::cpuField<Foam::scalar>>
Foam::devicelduMatrix<Foam::cpuField>::faceH
(
    const tmp<cpuField<scalar>>& tpsi
) const;

template Foam::tmp<Foam::cpuField<Foam::vector>>
Foam::devicelduMatrix<Foam::cpuField>::faceH
(
    const tmp<cpuField<vector>>& tpsi
) const;

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //


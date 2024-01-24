/*---------------------------------------------------------------------------*\
  =========                 |
  \\      /  F ield         | OpenFOAM: The Open Source CFD Toolbox
   \\    /   O peration     |
    \\  /    A nd           | www.openfoam.com
     \\/     M anipulation  |
-------------------------------------------------------------------------------
    Copyright (C) 2018-2021 OpenCFD Ltd.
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

// * * * * * * * * * * * * * * Static Data Members * * * * * * * * * * * * * //

template <typename Type>
const char* const Foam::cpuField<Type>::typeName("cpuField");


// * * * * * * * * * * * * * Static Member Functions * * * * * * * * * * * * //

// * * * * * * * * * * * * * * * * Constructors  * * * * * * * * * * * * * * //

template<class Type>
inline constexpr Foam::cpuField<Type>::cpuField() noexcept
:
    cpuList<Type>()
{}


template<class Type>
inline Foam::cpuField<Type>::cpuField(const label size, const Foam::zero)
:
    cpuList<Type>(size, Zero)
{}

template<class Type>
inline Foam::cpuField<Type>::cpuField(const label size, Type value)
:
    cpuList<Type>(size, value)
{}

template<class Type>
inline Foam::cpuField<Type>::cpuField(const label size, Type* srcData)
:
    cpuList<Type>(size, srcData)
{}

template<class Type>
inline Foam::cpuField<Type>::cpuField(const cpuField<Type>& fld)
:
    cpuList<Type>(fld)
{}

template<class Type>
inline Foam::cpuField<Type>::cpuField(cpuField<Type>& fld, bool reuse)
:
    cpuList<Type>(fld, reuse)
{}

template<class Type>
inline Foam::tmp<Foam::cpuField<Type>> Foam::cpuField<Type>::clone() const
{
    tmp<cpuField<Type>> fld
    (
        new cpuField<Type>(*this)
    );
    return fld;
}

// * * * * * * * * * * * * * * * Member Operators  * * * * * * * * * * * * * //

// ************************************************************************* //

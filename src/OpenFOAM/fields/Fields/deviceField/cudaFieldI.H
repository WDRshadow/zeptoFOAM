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
const char* const Foam::cudaField<Type>::typeName("cudaField");


// * * * * * * * * * * * * * Static Member Functions * * * * * * * * * * * * //

// * * * * * * * * * * * * * * * * Constructors  * * * * * * * * * * * * * * //

template<class Type>
inline constexpr Foam::cudaField<Type>::cudaField() noexcept
:
    cudaList<Type>()
{}


template<class Type>
inline Foam::cudaField<Type>::cudaField(const label size, const Foam::zero)
:
    cudaList<Type>(size, Zero)
{}

template<class Type>
inline Foam::cudaField<Type>::cudaField(const label size, Type value)
:
    cudaList<Type>(size, value)
{}

template<class Type>
inline Foam::cudaField<Type>::cudaField(const label size, Type* srcData)
:
    cudaList<Type>(size, srcData)
{}

template<class Type>
inline Foam::cudaField<Type>::cudaField(const cudaField<Type>& fld)
:
    cudaList<Type>(fld)
{}

template<class Type>
inline Foam::cudaField<Type>::cudaField(cudaField<Type>& fld, bool reuse)
:
    cudaList<Type>(fld, reuse)
{}

template<class Type>
inline Foam::tmp<Foam::cudaField<Type>> Foam::cudaField<Type>::clone() const
{
    tmp<cudaField<Type>> fld
    (
        new cudaField<Type>(*this)
    );
    return fld;
}

// * * * * * * * * * * * * * * * Member Operators  * * * * * * * * * * * * * //

// ************************************************************************* //

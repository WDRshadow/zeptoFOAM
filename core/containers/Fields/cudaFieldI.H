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

// * * * * * * * * * * * * * Static Member Functions * * * * * * * * * * * * //

// * * * * * * * * * * * * * * * * Constructors  * * * * * * * * * * * * * * //

template<class Type>
inline constexpr Foam::cudaField<Type>::cudaField(cudaMemoryPool& pool) noexcept
:
    cudaList<Type>(pool)
{}


template<class Type>
inline Foam::cudaField<Type>::cudaField(cudaMemoryPool& pool, const label len, const Foam::zero)
:
    cudaList<Type>(pool, len, Zero)
{}

template<class Type>
inline Foam::cudaField<Type>::cudaField(cudaMemoryPool& pool, const label len, Type value)
:
    cudaList<Type>(pool, len, value)
{}

template<class Type>
inline Foam::cudaField<Type>::cudaField(cudaMemoryPool& pool, const label len, Type* srcData)
:
    cudaList<Type>(pool, len, srcData)
{}

// * * * * * * * * * * * * * * * Member Operators  * * * * * * * * * * * * * //

// ************************************************************************* //

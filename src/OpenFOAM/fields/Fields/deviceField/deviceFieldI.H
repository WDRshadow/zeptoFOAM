/*---------------------------------------------------------------------------*\
-------------------------------------------------------------------------------
    Copyright (C) 2023-2024 CINECA
    Copyright (C) 2018-2021 OpenCFD Ltd.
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

// * * * * * * * * * * * * * * Static Data Members * * * * * * * * * * * * * //

template <typename Type>
const char* const Foam::deviceField<Type>::typeName("deviceField");


// * * * * * * * * * * * * * Static Member Functions * * * * * * * * * * * * //

// * * * * * * * * * * * * * * * * Constructors  * * * * * * * * * * * * * * //

template<class Type>
inline Foam::deviceField<Type>::deviceField(const label size, const Foam::zero)
:
    deviceList<Type>(size, Zero)
{}

template<class Type>
inline Foam::deviceField<Type>::deviceField(const label size, const Type value)
:
    deviceList<Type>(size, value)
{}

template<class Type>
inline Foam::deviceField<Type>::deviceField(const label size, const Type* srcData)
:
    deviceList<Type>(size, srcData)
{}

template<class Type>
inline Foam::deviceField<Type>::deviceField(const deviceField<Type>& fld)
:
    deviceList<Type>(fld)
{}

template<class Type>
inline Foam::deviceField<Type>::deviceField(deviceField<Type>& fld, bool reuse)
:
    deviceList<Type>(fld, reuse)
{}

template<class Type>
inline Foam::tmp<Foam::deviceField<Type>> Foam::deviceField<Type>::clone() const
{
    tmp<deviceField<Type>> fld
    (
        new deviceField<Type>(*this)
    );
    return fld;
}

// * * * * * * * * * * * * * * * Member Operators  * * * * * * * * * * * * * //
template<class Type>
inline void Foam::deviceField<Type>::operator=(deviceField<Type>&& rhs)
{
    deviceList<Type>::transfer(rhs);
}


template<class Type>
inline void Foam::deviceField<Type>::operator=(deviceList<Type>&& rhs)
{
    deviceList<Type>::transfer(rhs);
}
// ************************************************************************* //

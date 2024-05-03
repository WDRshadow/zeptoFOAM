/*---------------------------------------------------------------------------*\
  =========                 |
  \\      /  F ield         | OpenFOAM: The Open Source CFD Toolbox
   \\    /   O peration     |
    \\  /    A nd           | www.openfoam.com
     \\/     M anipulation  |
-------------------------------------------------------------------------------
    Copyright (C) 2011-2016 OpenFOAM Foundation
    Copyright (C) 2019-2023 OpenCFD Ltd.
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

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

namespace Foam
{

/* * * * * * * * * * * * * * * * Global Functions  * * * * * * * * * * * * * */

template<class Type>
scalar normL1(const deviceField<Type>& fld)
{
    scalar result;
    std::visit([&fld, &result](const auto& exec)
               { exec.template normL1<Type>(fld, result); },
                 fld.exec());
    return result;
}

template<class Type>
Type average(const deviceField<Type>& fld)
{
    Type result;
    std::visit([&fld, &result](const auto& exec)
               { exec.template average<Type>(fld, result); },
                 fld.exec());
    return result;
}

template<class Type>
Type sum(const deviceField<Type>& fld)
{
    Type result;
    std::visit([&fld, &result](const auto& exec)
               { exec.template sum<Type>(fld, result); },
                 fld.exec());
    return result;
}

template<class Type>
scalar dot
(
    const deviceField<Type>& fld1, 
    const deviceField<Type>& fld2
)
{
    scalar result;
    std::visit([&fld1, &fld2, &result](const auto& exec)
               { exec.template dot<Type>(fld1, fld2, result); },
                 fld1.exec());
    return result;
}

template<class Type>
Foam::tmp<Foam::deviceField<Type>> Foam::lerp
(
    const deviceField<Type>& tA,
    const deviceField<Type>& tB,
    const deviceField<scalar>& tC
)
{
    tmp<deviceField<Type>> tD
    (
        new deviceField<Type>(tA.size(), Type(pTraits<Type>::zero))
    );
    deviceField<Type>& tDRef = tD.ref();
    std::visit([&tA, &tB, &tC, &tDRef](const auto& exec)
               { exec.template lerp<Type>(tA, tB, tC, tDRef); },
                 tA.exec());
    return tD;
};

template<class Type>
Foam::tmp<Foam::deviceField<Type>> Foam::neg
(
    const deviceField<Type>& tA
)
{
    tmp<deviceField<Type>> tB = tA.clone();
    deviceField<Type>& tBRef = tB.ref();
    std::visit([&tA, &tBRef](const auto& exec)
               { exec.neg(tA, tBRef); },
                 tA.exec());
    return tB;
};

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

} // End namespace Foam

// * * * * * * * * * * * * * Explicit instantiations  * * * * * * * * * * * //

#define makedeviceFieldFunctions(Type)                                        \
    template Foam::scalar Foam::normL1(const Foam::deviceField<Type>& fld);   \
    template Foam::Type Foam::average(const Foam::deviceField<Type>& fld);    \
    template Foam::Type Foam::sum(const Foam::deviceField<Type>& fld);        \
    template Foam::scalar Foam::dot                                                 \
    (                                                                         \
        const Foam::deviceField<Foam::Type>& fld1,                            \
        const Foam::deviceField<Foam::Type>& fld2                             \
    );                                                                        \
    template Foam::tmp<Foam::deviceField<Foam::Type>> Foam::lerp              \
    (                                                                         \
        const Foam::deviceField<Foam::Type>& tA,                              \
        const Foam::deviceField<Foam::Type>& tB,                              \
        const Foam::deviceField<Foam::scalar>& tC                             \
    );                                                                        

template Foam::tmp<Foam::deviceField<Foam::scalar>> Foam::neg
(
        const Foam::deviceField<Foam::scalar>& tA
);

makedeviceFieldFunctions(scalar)
makedeviceFieldFunctions(vector)
makedeviceFieldFunctions(tensor)

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

// ************************************************************************* //

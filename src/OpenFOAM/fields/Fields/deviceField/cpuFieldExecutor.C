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

#include <cmath>

#include "label.H"
#include "scalar.H"
#include "vector.H"
#include "tensor.H"
#include "cpuFieldExecutor.H"
#include "deviceField.H"

// * * * * * * * * * * * * Public Member Functions * * * * * * * * * * * * * //

template<typename Type>
void Foam::cpuFieldExecutor::negate(deviceField<Type>& fld) const
{
    for (label celli=0; celli<fld.size(); ++celli)
    {
        fld[celli] = -fld[celli];
    }
}

template<typename Type>
void Foam::cpuFieldExecutor::dot
(
    const deviceField<Type>& fld1,
    const deviceField<Type>& fld2,
    scalar& result
) const
{
    const label nComps = pTraits<Type>::nComponents;
    result = 0.;
    const scalar* fldPtr1 = reinterpret_cast<const scalar*>(fld1.cdata());
    const scalar* fldPtr2 = reinterpret_cast<const scalar*>(fld2.cdata());
    for (label celli=0; celli<fld1.size(); ++celli)
    {
        for (label cmpt=0; cmpt<nComps; ++cmpt)
        {
            result += fldPtr1[celli*nComps + cmpt] * fldPtr2[celli*nComps + cmpt];
        }
    }
}

template<typename Type>
void Foam::cpuFieldExecutor::axpy
(
    deviceField<Type>& fldy,
    const deviceField<Type>& fldx,
    const scalar alpha
) const
{
    for (label celli=0; celli<fldx.size(); ++celli)
    {
        fldy[celli] += alpha*fldx[celli];
    }
}

template<typename Type>
void Foam::cpuFieldExecutor::aypx
(
    deviceField<Type>& fldy,
    const deviceField<Type>& fldx,
    const scalar beta
) const
{
    label nComps = pTraits<Type>::nComponents;
    const double* fldX = reinterpret_cast<const double*>(fldx.cdata());
    double* fldY = reinterpret_cast<double*>(fldy.data());
    for (int celli = 0; celli < nComps*fldy.size(); ++celli)
    {
        fldY[celli] *= beta;
        fldY[celli] += fldX[celli];
    }
}

template<typename Type>
void Foam::cpuFieldExecutor::component
(
    const deviceField<Type>& fld,
    deviceField<typename Foam::deviceField<Type>::cmptType>& fldCmpt,
    const label direction
) const
{
    const label nComps = pTraits<Type>::nComponents;
    const scalar* fldPtr = reinterpret_cast<const scalar*>(fld.cdata());
    scalar* fldCmptPtr = reinterpret_cast<scalar*>(fldCmpt.data());
    for (label celli=0; celli<fld.size(); ++celli)
    {
        fldCmptPtr[celli] = fldPtr[nComps*celli + direction];
    }
}

template<typename Type>
void Foam::cpuFieldExecutor::replace
(
    deviceField<Type>& fld,
    const deviceField<typename Foam::deviceField<Type>::cmptType>& fldCmpt,
    const label direction
) const
{
    const label nComps = pTraits<Type>::nComponents;
    scalar* fldPtr = reinterpret_cast<scalar*>(fld.data());
    const scalar* fldCmptPtr = reinterpret_cast<const scalar*>(fldCmpt.cdata());
    for (label celli=0; celli<fld.size(); ++celli)
    {
        fldPtr[nComps*celli + direction] = fldCmpt[celli];
    }
}

template<typename Type>
void Foam::cpuFieldExecutor::replace
(
    deviceField<Type>& fld,
    const label direction,
    const scalar value
) const
{
    const label nComps = pTraits<Type>::nComponents;
    scalar* fldPtr = reinterpret_cast<scalar*>(fld.data());
    for (label celli=0; celli<fld.size(); ++celli)
    {
        fldPtr[direction + nComps*celli] = value;
    }
}

template<typename Type>
void Foam::cpuFieldExecutor::normL1
(
    const deviceField<Type>& fld,
    scalar& result
) const
{
    label nComps = pTraits<Type>::nComponents;
    const scalar* fldPtr = reinterpret_cast<const scalar*>(fld.cdata());
    result = 0;
    for (label celli=0; celli<fld.size(); ++celli)
    {
        for (label cmpt = 0; cmpt < nComps; ++cmpt)
        {
            result += std::abs(fldPtr[celli*nComps + cmpt]);
        }
    }
}

template<typename Type>
void Foam::cpuFieldExecutor::average
(
    const deviceField<Type>& fld,
    Type& result
) const
{
    result = Zero;

    const label nCells = fld.size();
    const label nComps = pTraits<Type>::nComponents;
    const scalar* fldPtr = reinterpret_cast<const scalar*>(fld.cdata());
    scalar* resultPtr = reinterpret_cast<scalar*>(&result);

    for (label celli=0; celli<nCells; ++celli)
    {
        for (label cmpt=0; cmpt<nComps; ++cmpt)
        {
            resultPtr[cmpt] += fldPtr[celli];
        }
    }

    for (label cmpt=0; cmpt<nComps; ++cmpt)
    {
        resultPtr[cmpt] /= nCells;
    }
}

template<typename Type>
void Foam::cpuFieldExecutor::sum
(
    const deviceField<Type>& fld,
    Type& result
) const
{
    result = Zero;
    label nComps = pTraits<Type>::nComponents;
    const scalar* fldPtr = reinterpret_cast<const scalar*>(fld.cdata());
    scalar* resultPtr = reinterpret_cast<scalar*>(&result);

    for (label celli=0; celli<fld.size(); ++celli)
    {
        for (label cmpt=0; cmpt<nComps; ++cmpt)
        {
            resultPtr[cmpt] += fldPtr[celli];
        }
    }
}

template<typename Type>
void Foam::cpuFieldExecutor::reciprocal
(
    deviceField<Type>& fld
) const
{
    label nComps = pTraits<Type>::nComponents;
    scalar* fldPtr = reinterpret_cast<scalar*>(fld.data());

    for (label celli=0; celli<fld.size(); ++celli)
    {
        for (label cmpt=0; cmpt<nComps; ++cmpt)
        {
            fldPtr[cmpt + nComps*celli] = 1.0 / (fldPtr[cmpt + nComps*celli] + 1.e-20);
        }
    }
}

template<typename Type>
void Foam::cpuFieldExecutor::add
(
    deviceField<Type>& fld1,
    const deviceField<Type>& fld2
) const
{
    for (label celli=0; celli<fld1.size(); ++celli)
    {
        fld1[celli] += fld2[celli];
    }
}

template<typename Type>
void Foam::cpuFieldExecutor::subtract
(
    deviceField<Type>& fld1,
    const deviceField<Type>& fld2
) const
{
    for (label celli=0; celli<fld1.size(); ++celli)
    {
        fld1[celli] -= fld2[celli];
    }
}

template<typename Type>
void Foam::cpuFieldExecutor::mul
(
    deviceField<Type>& fld1,
    const deviceField<scalar>& fld2
) const
{
    for (label celli=0; celli<fld1.size(); ++celli)
    {
        fld1[celli] *= fld2[celli];
    }
}

template<typename Type>
void Foam::cpuFieldExecutor::divide
(
    deviceField<Type>& fld1,
    const deviceField<scalar>& fld2
) const
{
    const label nComps = pTraits<Type>::nComponents;
    scalar* fld1Ptr = reinterpret_cast<scalar*>(fld1.data());
    const scalar* fld2Ptr = reinterpret_cast<const scalar*>(fld2.cdata());

    for (label celli=0; celli<fld1.size(); ++celli)
    {
        for (label cmpt=0; cmpt<nComps; ++cmpt)
        {
            fld1Ptr[nComps*celli + cmpt] /= fld2Ptr[celli];
        }
    }
}

template<typename Type>
void Foam::cpuFieldExecutor::add
(
    deviceField<Type>& fld,
    const Type& value
) const
{
    const label nComps = pTraits<Type>::nComponents;
    scalar* fldPtr = reinterpret_cast<scalar*>(fld.data());
    const scalar* valuePtr = reinterpret_cast<const scalar*>(&value);

    for (label celli=0; celli<fld.size(); ++celli)
    {
        for (label cmpt=0; cmpt<nComps; ++cmpt)
        {
            fldPtr[cmpt + nComps*celli] += valuePtr[cmpt];
        }
    }
}

template<typename Type>
void Foam::cpuFieldExecutor::scale
(
    deviceField<Type>& fld,
    const scalar& value
) const
{
    label nComps = pTraits<Type>::nComponents;
    scalar* fldPtr = reinterpret_cast<scalar*>(fld.data());

    for (label celli=0; celli<nComps*fld.size(); ++celli)
    {
        fldPtr[celli] *= value;
    }
}

template<typename Type>
void Foam::cpuFieldExecutor::lerp
(
    const deviceField<Type>& fldA,
    const deviceField<Type>& fldB,
    const deviceField<scalar>& fldC,
    deviceField<Type>& fldD
) const
{
    for (label celli=0; celli<fldA.size(); ++celli)
    {
        fldD[celli] = (1.0 - fldC[celli])*fldA[celli] + fldC[celli]*fldB[celli];
    }
    return;
}

template<typename Type>
void Foam::cpuFieldExecutor::neg
(
    const deviceField<Type>& fldA,
    deviceField<Type>& fldB
) const
{
    const label nComps = pTraits<Type>::nComponents;
    const scalar* fldAPtr = reinterpret_cast<const scalar*>(fldA.cdata());
    scalar* fldBPtr = reinterpret_cast<scalar*>(fldB.data());
    for (label celli=0; celli<nComps*fldA.size(); ++celli)
    {
        fldBPtr[celli] = Foam::neg(fldAPtr[celli]);
    }
    return;
}

// * * * * * * * * * * * * * Explicit instantiations  * * * * * * * * * * * //

#define makecpuFieldExecutorFunctions(Type)                                                                                     \
template void Foam::cpuFieldExecutor::negate(Foam::deviceField<Type>&) const;                                                   \
template void Foam::cpuFieldExecutor::dot(const Foam::deviceField<Type>&, const Foam::deviceField<Type>&, Foam::scalar&) const; \
template void Foam::cpuFieldExecutor::axpy(Foam::deviceField<Type>&, const Foam::deviceField<Type>&, const Foam::scalar) const; \
template void Foam::cpuFieldExecutor::aypx(Foam::deviceField<Type>&, const Foam::deviceField<Type>&, const Foam::scalar) const; \
template void Foam::cpuFieldExecutor::component(const Foam::deviceField<Type>&, Foam::deviceField<typename Foam::deviceField<Type>::cmptType> &, const Foam::label) const; \
template void Foam::cpuFieldExecutor::replace(Foam::deviceField<Type>&, const Foam::deviceField<typename Foam::deviceField<Type>::cmptType>&, const Foam::label) const;    \
template void Foam::cpuFieldExecutor::replace(Foam::deviceField<Type>&, const Foam::label, const Foam::scalar) const; \
template void Foam::cpuFieldExecutor::normL1(const Foam::deviceField<Type>&, Foam::scalar&) const;                    \
template void Foam::cpuFieldExecutor::average(const Foam::deviceField<Type>&, Type&) const;                           \
template void Foam::cpuFieldExecutor::sum(const Foam::deviceField<Type>&, Type&) const;                               \
template void Foam::cpuFieldExecutor::reciprocal(Foam::deviceField<Type>&) const;                                     \
template void Foam::cpuFieldExecutor::add(Foam::deviceField<Type>&, const Foam::deviceField<Type>&) const;            \
template void Foam::cpuFieldExecutor::subtract(Foam::deviceField<Type>&, const Foam::deviceField<Type>&) const;       \
template void Foam::cpuFieldExecutor::mul(Foam::deviceField<Type>&, const Foam::deviceField<scalar>&) const;          \
template void Foam::cpuFieldExecutor::divide(Foam::deviceField<Type>&, const Foam::deviceField<scalar>&) const;       \
template void Foam::cpuFieldExecutor::add(Foam::deviceField<Type>&, const Type&) const;                               \
template void Foam::cpuFieldExecutor::scale(Foam::deviceField<Type>&, const scalar&) const;                           \
template void Foam::cpuFieldExecutor::lerp(const Foam::deviceField<Type>&, const Foam::deviceField<Type>&,            \
                                            const Foam::deviceField<scalar>&, deviceField<Type>& fldD) const;         \
template void Foam::cpuFieldExecutor::neg(const Foam::deviceField<Type>&, Foam::deviceField<Type>&) const;


makecpuFieldExecutorFunctions(Foam::scalar)
makecpuFieldExecutorFunctions(Foam::vector)
makecpuFieldExecutorFunctions(Foam::tensor)


// ************************************************************************* //


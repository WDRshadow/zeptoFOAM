/*---------------------------------------------------------------------------*\
-------------------------------------------------------------------------------
    Copyright (C) 2023-2024 CINECA
    Copyright (C) 2011-2016 OpenFOAM Foundation
    Copyright (C) 2015-2023 OpenCFD Ltd.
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
    Type* const __restrict__ fldPtr = fld.begin();

    for (label celli=0; celli<fld.size(); ++celli)
    {
        fldPtr[celli] = -fldPtr[celli];
    }
}

template<>
void Foam::cpuFieldExecutor::sumProd
(
    const deviceField<scalar>& fld1,
    const deviceField<scalar>& fld2,
    scalar& result
) const
{
    result = 0.;
    const scalar* const __restrict__ fldPtr1 = fld1.begin();
    const scalar* const __restrict__ fldPtr2 = fld2.begin();

    for (label celli=0; celli<fld1.size(); ++celli)
    {
        result += fldPtr1[celli] * fldPtr2[celli];
    }
}

template<>
void Foam::cpuFieldExecutor::sumProd
(
    const deviceField<vector>& fld1,
    const deviceField<vector>& fld2,
    scalar& result
) const
{
    result = 0.;
    const vector* const __restrict__ fldPtr1 = fld1.begin();
    const vector* const __restrict__ fldPtr2 = fld2.begin();

    for (label celli=0; celli<fld1.size(); ++celli)
    {
        result += fldPtr1[celli] & fldPtr2[celli];
    }
}

template<typename Type>
void Foam::cpuFieldExecutor::sumProd
(
    const deviceField<Type>& fld1,
    const deviceField<Type>& fld2,
    scalar& result
) const
{
    result = 0.;
    const Type* const __restrict__ fldPtr1 = fld1.begin();
    const Type* const __restrict__ fldPtr2 = fld2.begin();

    for (label celli=0; celli<fld1.size(); ++celli)
    {
        result += fldPtr1[celli] && fldPtr2[celli];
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
    const scalar* const __restrict__ fldPtr = reinterpret_cast<const scalar*>(fld.begin());
    scalar* const __restrict__ fldCmptPtr = reinterpret_cast<scalar*>(fldCmpt.begin());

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
    scalar* const __restrict__ fldPtr = reinterpret_cast<scalar*>(fld.begin());
    const scalar* const __restrict__ fldCmptPtr = reinterpret_cast<const scalar*>(fldCmpt.begin());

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
    scalar* const __restrict__ fldPtr = reinterpret_cast<scalar*>(fld.begin());

    for (label celli=0; celli<fld.size(); ++celli)
    {
        fldPtr[direction + nComps*celli] = value;
    }
}

template<typename Type>
void Foam::cpuFieldExecutor::magExecutor
(
    const deviceField<Type>& fld,
    deviceField<typename typeOfMag<Type>::type>& res
) const
{
    const Type* const __restrict__ fldPtr = fld.begin();
    typename typeOfMag<Type>::type* const __restrict__ resPtr = res.begin();
    for (label celli=0; celli<fld.size(); ++celli)
    {
        resPtr[celli] = mag(fldPtr[celli]);
    }
}

template<typename Type>
void Foam::cpuFieldExecutor::cmptMultiplyExecutor
(
    const deviceField<Type>& fld1,
    const deviceField<Type>& fld2,
    deviceField<Type>& res
) const
{
    const Type* const __restrict__ fld1Ptr = fld1.begin();
    const Type* const __restrict__ fld2Ptr = fld2.begin();
    Type* const __restrict__ resPtr = res.begin();
    for (label celli=0; celli<fld1.size(); ++celli)
    {
        resPtr[celli] = cmptMultiply(fld1Ptr[celli], fld2Ptr[celli]);
    }
}

template<typename Type>
void Foam::cpuFieldExecutor::sumMag
(
    const deviceField<Type>& fld,
    scalar& result
) const
{
    const Type* const __restrict__ fldPtr = fld.begin();
    result = 0;
    for (label celli=0; celli<fld.size(); ++celli)
    {
        result += mag(fldPtr[celli]);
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
    const scalar* const __restrict__ fldPtr = reinterpret_cast<const scalar*>(fld.begin());
    scalar* const __restrict__ resultPtr = reinterpret_cast<scalar*>(&result);

    for (label celli=0; celli<nCells; ++celli)
    {
        for (label cmpt=0; cmpt<nComps; ++cmpt)
        {
            resultPtr[cmpt] += fldPtr[celli*nComps + cmpt];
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
    const scalar* const __restrict__ fldPtr = reinterpret_cast<const scalar*>(fld.begin());
    scalar* const __restrict__ resultPtr = reinterpret_cast<scalar*>(&result);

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
    scalar* const __restrict__ fldPtr = reinterpret_cast<scalar*>(fld.begin());

    for (label celli=0; celli<fld.size(); ++celli)
    {
        for (label cmpt=0; cmpt<nComps; ++cmpt)
        {
            fldPtr[cmpt + nComps*celli] = 1.0 / (fldPtr[cmpt + nComps*celli] + SMALL);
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
    const Type* const __restrict__ fld2Ptr = fld2.begin();
    Type* const __restrict__ fld1Ptr = fld1.begin();

    for (label celli=0; celli<fld1.size(); ++celli)
    {
        fld1Ptr[celli] += fld2Ptr[celli];
    }
}

template<typename Type>
void Foam::cpuFieldExecutor::subtract
(
    deviceField<Type>& fld1,
    const deviceField<Type>& fld2
) const
{
    const Type* const __restrict__ fld2Ptr = fld2.begin();
    Type* const __restrict__ fld1Ptr = fld1.begin();

    for (label celli=0; celli<fld1.size(); ++celli)
    {
        fld1Ptr[celli] -= fld2Ptr[celli];
    }
}

template<typename Type>
void Foam::cpuFieldExecutor::mul
(
    deviceField<Type>& fld1,
    const deviceField<scalar>& fld2
) const
{
    const scalar* const __restrict__ fld2Ptr = fld2.begin();
    Type* const __restrict__ fld1Ptr = fld1.begin();

    for (label celli=0; celli<fld1.size(); ++celli)
    {
        fld1Ptr[celli] *= fld2Ptr[celli];
    }
}

template<typename Type>
void Foam::cpuFieldExecutor::divide
(
    deviceField<Type>& fld1,
    const deviceField<scalar>& fld2
) const
{
    Type* const __restrict__ fld1Ptr = fld1.begin();
    const scalar* const __restrict__ fld2Ptr = fld2.begin();

    for (label celli=0; celli<fld1.size(); ++celli)
    {
        fld1Ptr[celli] /= fld2Ptr[celli];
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
    scalar* const __restrict__ fldPtr = reinterpret_cast<scalar*>(fld.begin());
    const scalar* const __restrict__ valuePtr = reinterpret_cast<const scalar*>(&value);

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
    Type* const __restrict__ fldPtr = fld.begin();

    for (label celli=0; celli<fld.size(); ++celli)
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
    const Type* const __restrict__ fldAPtr = fldA.begin();
    const Type* const __restrict__ fldBPtr = fldB.begin();
    const scalar* const __restrict__ fldCPtr = fldC.begin();
    Type* const __restrict__ fldDPtr = fldD.begin();

    for (label celli=0; celli<fldA.size(); ++celli)
    {
        fldDPtr[celli] = (1.0 - fldCPtr[celli])*fldAPtr[celli] + fldCPtr[celli]*fldBPtr[celli];
    }
}

void Foam::cpuFieldExecutor::neg
(
    const deviceField<scalar>& fldA,
    deviceField<scalar>& fldB
) const
{
    const scalar* const __restrict__ fldAPtr = fldA.begin();
    scalar* const __restrict__ fldBPtr = fldB.begin();

    for (label celli=0; celli<fldA.size(); ++celli)
    {
        fldBPtr[celli] = Foam::neg(fldAPtr[celli]);
    }
}

void Foam::cpuFieldExecutor::min
(
    const deviceField<scalar>& fldA,
    scalar& minValue
) const
{
    const scalar* const __restrict__ fldAPtr = fldA.begin();
    minValue = GREAT;
    for (label celli=0; celli<fldA.size(); ++celli)
    {
        minValue = Foam::min(fldAPtr[celli], minValue);
    }
}

void Foam::cpuFieldExecutor::max
(
    const deviceField<scalar>& fldA,
    scalar& maxValue
) const
{
    const scalar* const __restrict__ fldAPtr = fldA.begin();
    maxValue = -GREAT;
    for (label celli=0; celli<fldA.size(); ++celli)
    {
        maxValue = Foam::max(fldAPtr[celli], maxValue);
    }
}

void Foam::cpuFieldExecutor::min
(
    const deviceField<scalar>& fldA,
    scalar val,
    deviceField<scalar>& fldB
) const
{
    const scalar* const __restrict__ fldAPtr = fldA.begin();
    scalar* const __restrict__ fldBPtr = fldB.begin();

    for (label celli=0; celli<fldA.size(); ++celli)
    {
        fldBPtr[celli] = Foam::min(fldAPtr[celli], val);
    }
}

void Foam::cpuFieldExecutor::max
(
    const deviceField<scalar>& fldA,
    scalar  val,
    deviceField<scalar>& fldB
) const
{
    const scalar* const __restrict__ fldAPtr = fldA.begin();
    scalar* const __restrict__ fldBPtr = fldB.begin();

    for (label celli=0; celli<fldA.size(); ++celli)
    {
        fldBPtr[celli] = Foam::max(fldAPtr[celli], val);
    }
}

void Foam::cpuFieldExecutor::max
(
    const deviceField<scalar>& fldA,
    const deviceField<scalar>& fldB,
    deviceField<scalar>& fldC
) const
{

    const scalar* const __restrict__ fldAPtr = fldA.begin();
    const scalar* const __restrict__ fldBPtr = fldB.begin();
    scalar* const __restrict__ fldCPtr = fldC.begin();

    for (label celli=0; celli<fldA.size(); ++celli)
    {
        fldCPtr[celli] = Foam::max(fldAPtr[celli], fldBPtr[celli]);
    }
}

void Foam::cpuFieldExecutor::min
(
    const deviceField<scalar>& fldA,
    const deviceField<scalar>& fldB,
    deviceField<scalar>& fldC
) const
{

    const scalar* const __restrict__ fldAPtr = fldA.begin();
    const scalar* const __restrict__ fldBPtr = fldB.begin();
    scalar* const __restrict__ fldCPtr = fldC.begin();

    for (label celli=0; celli<fldA.size(); ++celli)
    {
        fldCPtr[celli] = Foam::min(fldAPtr[celli], fldBPtr[celli]);
    }
}

void Foam::cpuFieldExecutor::pos0
(
    const deviceField<scalar>& fldA,
    deviceField<scalar>& fldB
) const
{
    const scalar* const __restrict__ fldAPtr = fldA.begin();
    scalar* const __restrict__ fldBPtr = fldB.begin();

    for (label celli=0; celli<fldA.size(); ++celli)
    {
        fldBPtr[celli] = (fldAPtr[celli] >= 0) ? 1 : 0;
    }
}

void Foam::cpuFieldExecutor::pos
(
    const deviceField<scalar>& fldA,
    deviceField<scalar>& fldB
) const
{
    const scalar* const __restrict__ fldAPtr = fldA.begin();
    scalar* const __restrict__ fldBPtr = fldB.begin();

    for (label celli=0; celli<fldA.size(); ++celli)
    {
        fldBPtr[celli] = (fldAPtr[celli] > 0) ? 1 : 0;
    }
}

void Foam::cpuFieldExecutor::sqrt
(
    const deviceField<scalar>& fldA,
    deviceField<scalar>& fldB
) const
{
    const scalar* const __restrict__ fldAPtr = fldA.begin();
    scalar* const __restrict__ fldBPtr = fldB.begin();

    for (label celli=0; celli<fldA.size(); ++celli)
    {
        fldBPtr[celli] = std::sqrt(fldAPtr[celli]);
    }
    return;
}

void Foam::cpuFieldExecutor::innerVec
(
    const deviceField<vector>& fld1,
    const deviceField<vector>& fld2,
          deviceField<scalar>& result
) const
{
    const vector* const __restrict__ fld1Ptr = fld1.begin();
    const vector* const __restrict__ fld2Ptr = fld2.begin();
    scalar* const __restrict__ resultPtr = result.begin();

    for (label celli=0; celli<fld1.size(); ++celli)
    {
        resultPtr[celli] = fld1Ptr[celli][0]*fld2Ptr[celli][0]
                         + fld1Ptr[celli][1]*fld2Ptr[celli][1]
                         + fld1Ptr[celli][2]*fld2Ptr[celli][2];
    }
    return;
}

template<typename Type>
void Foam::cpuFieldExecutor::sqrExecutor
(
    const deviceField<Type>& fld,
    deviceField<typename outerProduct1<Type>::type>& res
) const
{
    typedef typename outerProduct1<Type>::type resultType;
    const Type* const __restrict__ fldPtr = fld.begin();
    resultType* const __restrict__ resPtr = res.begin();

    for (label celli=0; celli<fld.size(); ++celli)
    {
        resPtr[celli] = sqr(fldPtr[celli]);
    }
}

void Foam::cpuFieldExecutor::constDividedByField
(
    const scalar s,
    deviceField<scalar>& fld
) const
{
    scalar* const __restrict__ fldPtr = fld.begin();

    for (label celli=0; celli<fld.size(); ++celli)
    {
        fldPtr[celli] = s/fldPtr[celli];
    }
    return;
}

// * * * * * * * * * * * * * Explicit instantiations  * * * * * * * * * * * //

#define makecpuFieldExecutorFunctions(Type)                                                                               \
    template void Foam::cpuFieldExecutor::negate(Foam::deviceField<Type>&) const;                                         \
    template void Foam::cpuFieldExecutor::component(const Foam::deviceField<Type>&,                                       \
                                                    Foam::deviceField<typename Foam::deviceField<Type>::cmptType> &,      \
                                                    const Foam::label) const;                                             \
    template void Foam::cpuFieldExecutor::replace(Foam::deviceField<Type>&,                                               \
                                                    const Foam::deviceField<typename Foam::deviceField<Type>::cmptType>&, \
                                                    const Foam::label) const;                                             \
    template void Foam::cpuFieldExecutor::replace(Foam::deviceField<Type>&, const Foam::label, const Foam::scalar) const; \
    template void Foam::cpuFieldExecutor::magExecutor(const Foam::deviceField<Type>& fld,                                 \
                                                     Foam::deviceField<typename Foam::typeOfMag<Type>::type>& res) const; \
    template void Foam::cpuFieldExecutor::cmptMultiplyExecutor(const Foam::deviceField<Type>& fld1,                       \
                                                const Foam::deviceField<Type>& fld2, Foam::deviceField<Type>& res) const; \
    template void Foam::cpuFieldExecutor::sumMag(const Foam::deviceField<Type>&, Foam::scalar&) const;                    \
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
                                                const Foam::deviceField<scalar>&, deviceField<Type>& fldD) const;

template void Foam::cpuFieldExecutor::sumProd
(
    const Foam::deviceField<Foam::tensor>&,
    const Foam::deviceField<Foam::tensor>&,
    Foam::scalar&
) const;

template void Foam::cpuFieldExecutor::sqrExecutor
(
    const Foam::deviceField<Foam::scalar>& fld,
    Foam::deviceField<typename Foam::outerProduct1<Foam::scalar>::type>& res
) const;
template void Foam::cpuFieldExecutor::sqrExecutor
(
    const Foam::deviceField<Foam::vector>& fld,
    Foam::deviceField<typename Foam::outerProduct1<Foam::vector>::type>& res
) const;

makecpuFieldExecutorFunctions(Foam::scalar)
makecpuFieldExecutorFunctions(Foam::vector)
makecpuFieldExecutorFunctions(Foam::tensor)


// ************************************************************************* //


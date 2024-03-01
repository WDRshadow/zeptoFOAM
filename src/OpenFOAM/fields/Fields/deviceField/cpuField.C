/*---------------------------------------------------------------------------*\
  =========                 |
  \\      /  F ield         | OpenFOAM: The Open Source CFD Toolbox
   \\    /   O peration     |
    \\  /    A nd           | www.openfoam.com
     \\/     M anipulation  |
-------------------------------------------------------------------------------
    Copyright (C) 2011-2016 OpenFOAM Foundation
    Copyright (C) 2015-2022 OpenCFD Ltd.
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

#include <cstdio>
#include <cmath>

#include "cpuField.H"

// * * * * * * * * * * * * * * * * Constructors  * * * * * * * * * * * * * * //

// * * * * * * * * * * * * * * * Member Functions  * * * * * * * * * * * * * //

template<class Type>
void Foam::cpuField<Type>::negate()
{
    for (label celli = 0; celli < this->size(); ++celli)
    {
        this->v_[celli] = -this->v_[celli];
    }
}

//- Perform dot product between two fields
template<class Type>
double Foam::cpuField<Type>::dot(const cpuField<Type>& fld) const
{
    double result = 0;
    label nComps = pTraits<Type>::nComponents;
    const double* fldX = reinterpret_cast<const double*>(this->cdata());
    const double* fldY = reinterpret_cast<const double*>(fld.cdata());
    for (int celli = 0; celli < fld.size(); ++celli)
    {
        for (int cmpt = 0; cmpt < nComps; ++cmpt)
        {
            result += fldX[celli*nComps + cmpt]
                    * fldY[celli*nComps + cmpt];
        }
    }
    return result;
}

// y = alpha * x + y
template<class Type>
void Foam::cpuField<Type>::axpy(const scalar alpha, const cpuField<Type>& x)
{
    label nComps = pTraits<Type>::nComponents;
    const double * fldX = reinterpret_cast<const double*>(x.cdata());
    double * fldY = reinterpret_cast<double*>(this->data());
    for (int celli = 0; celli < nComps*this->size(); ++celli)
    {
        fldY[celli] += alpha*fldX[celli];
    }
    return;
}

// y = x + beta * y
template<class Type>
void Foam::cpuField<Type>::aypx(const scalar beta, const cpuField<Type>& x)
{
    label nComps = pTraits<Type>::nComponents;
    const double* fldX = reinterpret_cast<const double*>(x.cdata());
    double* fldY = reinterpret_cast<double*>(this->data());
    for (int celli = 0; celli < nComps*this->size(); ++celli)
    {
        fldY[celli] *= beta;
        fldY[celli] += fldX[celli];
    }
    return;
}

//- Return a component field of the field
template<class Type>
Foam::tmp<Foam::cpuField<typename Foam::cpuField<Type>::cmptType>>
Foam::cpuField<Type>::component(const label direction) const
{
    auto tres = tmp<cpuField<cmptType>>::New(this->size());
    label nComps = pTraits<Type>::nComponents;
    const double* src = reinterpret_cast<const double*>(this->cdata());
    double* dest = reinterpret_cast<double*>(tres.ref().data());
    for (int celli = 0; celli < this->size(); ++celli)
    {
        dest[celli] = src[nComps*celli + direction];
    }
    return tres;
}

template<class Type>
void Foam::cpuField<Type>::replace
(
    const label direction,
    const cpuField<typename Foam::cpuField<Type>::cmptType>& fldCmpt
)
{
    label nComps = pTraits<Type>::nComponents;
    const double* src = reinterpret_cast<const double*>(fldCmpt.cdata());
    double* dest = reinterpret_cast<double*>(this->data());
    for (int celli = 0; celli < this->size(); ++celli)
    {
        dest[nComps*celli + direction] = src[celli];
    }
    return;
}

template<class Type>
void Foam::cpuField<Type>::replace
(
    const label direction,
    const tmp<cpuField<typename Foam::cpuField<Type>::cmptType>> tfldCmpt
)
{
    this->replace(direction, tfldCmpt.ref());
}

//- Replace a component of the field with field
template<class Type>
void Foam::cpuField<Type>::replace
(
    const label direction,
    const scalar value
)
{
    label nComps = pTraits<Type>::nComponents;
    scalar* fld = reinterpret_cast<scalar*>(this->data());

    for (label celli=0; celli<this->size(); ++celli)
    {
        fld[direction + nComps*celli] = value;
    }
}

// Return the L1 norm of the field
template<class Type>
Foam::scalar Foam::cpuField<Type>::normL1() const
{
    label nComps = pTraits<Type>::nComponents;
    const double* fld = reinterpret_cast<const double*>(this->cdata());
    scalar result = 0;
    for (int celli = 0; celli < this->size(); ++celli)
    {
        for (int cmpt = 0; cmpt < nComps; ++cmpt)
        {
            result += std::abs(fld[celli*nComps + cmpt]);
        }
    }
    return result;
}

// Return the average of the field elements
template<class Type>
Type Foam::cpuField<Type>::average() const
{
    Type temp = Zero;
    label nComps = pTraits<Type>::nComponents;
    const double* fld = reinterpret_cast<const double*>(this->cdata());
    double* result = reinterpret_cast<double*>(&temp);
    for (int celli = 0; celli < this->size(); ++celli)
    {
        for (int cmpt = 0; cmpt < nComps; ++cmpt)
        {
            result[cmpt] += fld[celli];
        }
    }
    for (int cmpt = 0; cmpt < nComps; ++cmpt)
    {
        result[cmpt] /= this->size();
    }
    return temp;
}

// Return the average of the field elements
template<class Type>
Type Foam::cpuField<Type>::sum() const
{
    Type temp = Zero;
    label nComps = pTraits<Type>::nComponents;
    const double* fld = reinterpret_cast<const double*>(this->cdata());
    double* result = reinterpret_cast<double*>(&temp);
    for (int celli = 0; celli < this->size(); ++celli)
    {
        for (int cmpt = 0; cmpt < nComps; ++cmpt)
        {
            result[cmpt] += fld[celli];
        }
    }
    return temp;
}

//- Returns reciprocal of the field
template<class Type>
void Foam::cpuField<Type>::reciprocal()
{
    label nComps = pTraits<Type>::nComponents;
    scalar* v = reinterpret_cast<scalar*>(this->data());

    for (label celli=0; celli<this->size(); ++celli)
    {
        for (label cmpt=0; cmpt<nComps; ++cmpt)
        {
            v[cmpt + nComps*celli] = 1.0 / (v[cmpt + nComps*celli] + 1.e-20);
        }
    }
}

// * * * * * * * * * * * * * * * Member Operators  * * * * * * * * * * * * * //

//- Copies data from one field to another already initialized
template<class Type>
void Foam::cpuField<Type>::operator=(const cpuField<Type>& fld)
{
    cpuList<Type>::operator=(fld);
}

//- Copies a constant value to the whole field
template<class Type>
void Foam::cpuField<Type>::operator=(const Type& value)
{
    cpuList<Type>::operator=(value);
}

//- Sums a field to field
template<class Type>
void Foam::cpuField<Type>::operator+=(const cpuField<Type>& fld)
{
    for (label celli=0; celli<this->size(); ++celli)
    {
        (*this)[celli] += fld[celli];
    }
}

//- Sums a tmp field to field
template<class Type>
void Foam::cpuField<Type>::operator+=(const tmp<cpuField<Type>>& fld)
{
    this->operator+=(fld.ref());
}

//- Subtracts a field from field
template<class Type>
void Foam::cpuField<Type>::operator-=(const cpuField<Type>& fld)
{
    for (label celli=0; celli<this->size(); ++celli)
    {
        (*this)[celli] -= fld[celli];
    }
}

//- Subtracts a tmp field from field
template<class Type>
void Foam::cpuField<Type>::operator-=(const tmp<cpuField<Type>>& fld)
{
    this->operator-=(fld.ref());
}

//- Multiplies a field with field
template<class Type>
void Foam::cpuField<Type>::operator*=(const cpuField<scalar>& fld)
{
    for (label celli=0; celli<this->size(); ++celli)
    {
        (*this)[celli] *= fld[celli];
    }
}

//- Multiplies a tmp field with field
template<class Type>
void Foam::cpuField<Type>::operator*=(const tmp<cpuField<scalar>>& fld)
{
    this->operator*=(fld.ref());
}

//- Divides field by a field
template<class Type>
void Foam::cpuField<Type>::operator/=(const cpuField<scalar>& fld)
{
    label nComps = pTraits<Type>::nComponents;
    const double* fldPtr = reinterpret_cast<const double*>(fld.cdata());
    double* result = reinterpret_cast<double*>(this->data());
    for (int celli = 0; celli < this->size(); ++celli)
    {
        for (int cmpt = 0; cmpt < nComps; ++ cmpt)
        {
            result[nComps*celli + cmpt] /= fldPtr[celli];
        }
    }
}

//- Divides field by a tmp field
template<class Type>
void Foam::cpuField<Type>::operator/=(const tmp<cpuField<scalar>>& fld)
{
    this->operator/=(fld.ref());
}

//- Sums a scalar value to field
template<class Type>
void Foam::cpuField<Type>::operator+=(const Type& value)
{
    label nComps = pTraits<Type>::nComponents;
    const double* offset = reinterpret_cast<const double*>(&value);
    double* result = reinterpret_cast<double*>(this->data());
    for (int celli = 0; celli < this->size(); ++celli)
    {
        for (int cmpt = 0; cmpt < nComps; ++cmpt)
        {
            result[cmpt + nComps*celli] += offset[cmpt];
        }
    }
}

//- Subtracts a scalar value to field
template<class Type>
void Foam::cpuField<Type>::operator-=(const Type& value)
{
    this->operator+=(-value);
}

//- Multiplies field by a scalar value
template<class Type>
void Foam::cpuField<Type>::operator*=(const scalar& value)
{
    label nComps = pTraits<Type>::nComponents;
    const double scalingFactor = static_cast<double>(value);
    double* result = reinterpret_cast<double*>(this->data());
    for (int celli = 0; celli < nComps*this->size(); ++celli)
    {
        result[celli] *= scalingFactor;
    }
}

//- Divides field by a scalar value
template<class Type>
void Foam::cpuField<Type>::operator/=(const scalar& value)
{
    this->operator*=(1.0/(static_cast<double>(value)));
}

// * * * * * * * * * * * * * * * Global Operators  * * * * * * * * * * * * * //

template<class Type>
Foam::tmp<Foam::cpuField<Type>> Foam::operator-
(
    cpuField<Type>& tA
)
{
    tA.negate();
    return tA;
}

template<class Type>
Foam::tmp<Foam::cpuField<Type>> Foam::operator+
(
    const cpuField<Type>& tA,
    const cpuField<Type>& tB
)
{
    tmp<cpuField<Type>> tC = tA.clone();
    tC.ref() += tB;
    return tC;
}

template<class Type>
Foam::tmp<Foam::cpuField<Type>> Foam::operator-
(
    const cpuField<Type>& tA,
    const cpuField<Type>& tB
)
{
    tmp<cpuField<Type>> tC = tA.clone();
    tC.ref() -= tB;
    return tC;
}

template<class Type>
Foam::tmp<Foam::cpuField<Type>> Foam::operator*
(
    const cpuField<Type>& tA,
    const cpuField<scalar>& tB
)
{
    tmp<cpuField<Type>> tC = tA.clone();
    tC.ref() *= tB;
    return tC;
}

template<class Type>
Foam::tmp<Foam::cpuField<Type>> Foam::operator/
(
    const cpuField<Type>& tA,
    const cpuField<scalar>& tB
)
{
    tmp<cpuField<Type>> tC = tA.clone();
    tC.ref() /= tB;
    return tC;
}

// * * * * * * * * * * * * * * * Ostream Operator  * * * * * * * * * * * * * //
template<class Type>
Foam::Ostream& Foam::operator<<(Ostream& os, const cpuField<Type>& f)
{
    os  << static_cast<const cpuList<Type>&>(f);
    return os;
}


template<class Type>
Foam::Ostream& Foam::operator<<(Ostream& os, const tmp<cpuField<Type>>& tf)
{
    os  << tf();
    tf.clear();
    return os;
}

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

// #include "FieldFunctions.C"

// * * * * * * * * * * * *  Explicit instantiations * * * * * * * * * * * *  //

template class Foam::cpuField<Foam::scalar>;
template class Foam::cpuField<Foam::vector>;
template class Foam::cpuField<Foam::tensor>;

#define makeFieldUnaryGlobalOperator(deviceField, TypeA, Op)                  \
    template Foam::tmp<Foam::deviceField<Foam::TypeA>> Foam::operator Op (    \
        Foam::deviceField<Foam::TypeA>& tA                                    \
    );

#define makeFieldGlobalOperator(deviceField, TypeA, TypeB, Op)                \
    template Foam::tmp<Foam::deviceField<Foam::TypeA>> Foam::operator Op (    \
        const Foam::deviceField<Foam::TypeA>& tA,                             \
        const Foam::deviceField<Foam::TypeB>& tB                              \
    );

template Foam::Ostream& Foam::operator<<(Foam::Ostream& os, const Foam::tmp<Foam::cpuField<Foam::scalar>>& tf);
template Foam::Ostream& Foam::operator<<(Foam::Ostream& os, const Foam::tmp<Foam::cpuField<Foam::vector>>& tf);
template Foam::Ostream& Foam::operator<<(Foam::Ostream& os, const Foam::tmp<Foam::cpuField<Foam::tensor>>& tf);

template Foam::Ostream& Foam::operator<<(Foam::Ostream& os, const Foam::cpuField<Foam::scalar>& f);
template Foam::Ostream& Foam::operator<<(Foam::Ostream& os, const Foam::cpuField<Foam::vector>& f);
template Foam::Ostream& Foam::operator<<(Foam::Ostream& os, const Foam::cpuField<Foam::tensor>& f);

makeFieldUnaryGlobalOperator(cpuField, scalar, -)
makeFieldUnaryGlobalOperator(cpuField, vector, -)
makeFieldUnaryGlobalOperator(cpuField, tensor, -)

makeFieldGlobalOperator(cpuField, scalar, scalar, +)
makeFieldGlobalOperator(cpuField, vector, vector, +)
makeFieldGlobalOperator(cpuField, tensor, tensor, +)

makeFieldGlobalOperator(cpuField, scalar, scalar, -)
makeFieldGlobalOperator(cpuField, vector, vector, -)
makeFieldGlobalOperator(cpuField, tensor, tensor, -)

makeFieldGlobalOperator(cpuField, scalar, scalar, *)
makeFieldGlobalOperator(cpuField, vector, scalar, *)
makeFieldGlobalOperator(cpuField, tensor, scalar, *)

makeFieldGlobalOperator(cpuField, scalar, scalar, /)
makeFieldGlobalOperator(cpuField, vector, scalar, /)
makeFieldGlobalOperator(cpuField, tensor, scalar, /)

// ************************************************************************* //

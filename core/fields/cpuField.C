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

// #include "FieldMapper.H"
// #include "FieldM.H"
// #include "dictionary.H"
// #include "contiguous.H"
// #include "mapDistributeBase.H"
#include "cpuField.H"
#include "cpuFields.H"
#include "kernels.H"

// * * * * * * * * * * * * * * * * Constructors  * * * * * * * * * * * * * * //

// * * * * * * * * * * * * * * * Member Functions  * * * * * * * * * * * * * //

#ifndef have_cuda

//- Perform dot product between two fields
template<class Type>
double Foam::cpuField<Type>::dot(const cpuField<Type>& fld) const
{
    return kernels::computeDot<pTraits<Type>::nComponents>
    (
        fld.size(),
        reinterpret_cast<const double*>(this->cdata()),
        reinterpret_cast<const double*>(fld.cdata())
    );
}

// y = alpha * x + y
template<class Type>
void Foam::cpuField<Type>::axpy(const scalar alpha, const cpuField<Type>& x)
{
    kernels::computeAxpy<pTraits<Type>::nComponents>
    (
        this->size(),
        alpha,
        reinterpret_cast<const double*>(x.cdata()),
        reinterpret_cast<double*>(this->data())
    );
    return;
}

// y = x + beta * y
template<class Type>
void Foam::cpuField<Type>::aypx(const scalar beta, const cpuField<Type>& x)
{
    kernels::computeAypx<pTraits<Type>::nComponents>
    (
        this->size(),
        beta,
        reinterpret_cast<const double*>(x.cdata()),
        reinterpret_cast<double*>(this->data())
    );
    return;
}

//- Return a component field of the field
template<class Type>
Foam::tmp<Foam::cpuField<typename Foam::cpuField<Type>::cmptType>>
Foam::cpuField<Type>::component(const label direction) const
{
    auto tres = tmp<cpuField<cmptType>>::New(this->size());
    kernels::extractComponent<pTraits<Type>::nComponents>
    (
        direction,
        this->size(),
        reinterpret_cast<const double*>(this->cdata()),
        reinterpret_cast<double*>(tres.ref().data())
    );
    return tres;
}

//- Replace a component of the field with field
template<class Type>
void Foam::cpuField<Type>::replace
(
    const label direction,
    const cpuField<typename Foam::cpuField<Type>::cmptType>&fldCmpt
)
{
    kernels::replaceComponent<pTraits<Type>::nComponents>
    (
        direction,
        this->size(),
        reinterpret_cast<const double*>(fldCmpt.cdata()),
        reinterpret_cast<double*>(this->data())
    );
    return;
}

// Return the L1 norm of the field
template<class Type>
Foam::scalar Foam::cpuField<Type>::normL1() const
{
    return kernels::computeNormL1<pTraits<Type>::nComponents>
    (
        this->size(),
        reinterpret_cast<const double*>(this->cdata())
    );
}

// Return the average of the field elements
template<class Type>
Type Foam::cpuField<Type>::average() const
{
    Type result = Zero;
    kernels::computeAverage<pTraits<Type>::nComponents>
    (
        this->size(),
        reinterpret_cast<const double*>(this->cdata()),
        reinterpret_cast<double*>(&result)
    );
    return result;
}

//- Returns reciprocal of the field
template<class Type>
Foam::tmp<Foam::cpuField<Type>> Foam::cpuField<Type>::reciprocal() const
{
    tmp<cpuField<Type>> tempFld(this->size());
    kernels::computeReciprocal<pTraits<Type>::nComponents>
    (
        this->size(),
        reinterpret_cast<const double*>(this->cdata()),
        reinterpret_cast<double*>(tempFld.ref().data())
    );
    return tempFld;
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
void Foam::cpuField<Type>::operator=(Type& value)
{
    cpuList<Type>::operator=(value);
}

//- Sums a field to field
template<class Type>
void Foam::cpuField<Type>::operator+=(const cpuField<Type>& fld)
{
    kernels::computeUnarySumField<pTraits<Type>::nComponents>
    (
        this->size(),
        reinterpret_cast<const double*>(fld.cdata()),
        reinterpret_cast<double*>(this->data())
    );
}

//- Sums a tmp field to field
template<class Type>
void Foam::cpuField<Type>::operator+=(const tmp<cpuField<Type>>& fld)
{
    kernels::computeUnarySumField<pTraits<Type>::nComponents>
    (
        this->size(),
        reinterpret_cast<const double*>(fld.ref().cdata()),
        reinterpret_cast<double*>(this->data())
    );
}

//- Subtracts a field from field
template<class Type>
void Foam::cpuField<Type>::operator-=(const cpuField<Type>& fld)
{
    kernels::computeUnarySubtractionField<pTraits<Type>::nComponents>
    (
        this->size(),
        reinterpret_cast<const double*>(fld.cdata()),
        reinterpret_cast<double*>(this->data())
    );
}

//- Subtracts a tmp field from field
template<class Type>
void Foam::cpuField<Type>::operator-=(const tmp<cpuField<Type>>& fld)
{
    kernels::computeUnarySubtractionField<pTraits<Type>::nComponents>
    (
        this->size(),
        reinterpret_cast<const double*>(fld.ref().cdata()),
        reinterpret_cast<double*>(this->data())
    );
}

//- Multiplies a field with field
template<class Type>
void Foam::cpuField<Type>::operator*=(const cpuField<Type>& fld)
{
    kernels::computeUnaryProductField<pTraits<Type>::nComponents>
    (
        this->size(),
        reinterpret_cast<const double*>(fld.cdata()),
        reinterpret_cast<double*>(this->data())
    );
}

//- Multiplies a tmp field with field
template<class Type>
void Foam::cpuField<Type>::operator*=(const tmp<cpuField<Type>>& fld)
{
    kernels::computeUnaryProductField<pTraits<Type>::nComponents>
    (
        this->size(),
        reinterpret_cast<const double*>(fld.ref().cdata()),
        reinterpret_cast<double*>(this->data())
    );
}

//- Divides field by a field
template<class Type>
void Foam::cpuField<Type>::operator/=(const cpuField<scalar>& fld)
{
    kernels::computeUnaryDivisionField<pTraits<Type>::nComponents>
    (
        this->size(),
        reinterpret_cast<const double*>(fld.cdata()),
        reinterpret_cast<double*>(this->data())
    );
}

//- Divides field by a tmp field
template<class Type>
void Foam::cpuField<Type>::operator/=(const tmp<cpuField<scalar>>& fld)
{
    kernels::computeUnaryDivisionField<pTraits<Type>::nComponents>
    (
        this->size(),
        reinterpret_cast<const double*>(fld.ref().cdata()),
        reinterpret_cast<double*>(this->data())
    );
}

//- Sums a scalar value to field
template<class Type>
void Foam::cpuField<Type>::operator+=(const Type& value)
{
    kernels::computeOffset<pTraits<Type>::nComponents>
    (
        this->size(),
        reinterpret_cast<const double*>(&value),
        reinterpret_cast<double*>(this->data())
    );
}

//- Subtracts a scalar value to field
template<class Type>
void Foam::cpuField<Type>::operator-=(const Type& value)
{
    Type valueReciprocal = -value;
    kernels::computeOffset<pTraits<Type>::nComponents>
    (
        this->size(),
        reinterpret_cast<const double*>(&valueReciprocal),
        reinterpret_cast<double*>(this->data())
    );
}

//- Multiplies field by a scalar value
template<class Type>
void Foam::cpuField<Type>::operator*=(const scalar& value)
{
    kernels::computeScaling<pTraits<Type>::nComponents>
    (
        this->size(),
        static_cast<double>(value),
        reinterpret_cast<double*>(this->data())
    );
}

//- Divides field by a scalar value
template<class Type>
void Foam::cpuField<Type>::operator/=(const scalar& value)
{
    const double valueInverse = 1.0/(static_cast<double>(value));
    kernels::computeScaling<pTraits<Type>::nComponents>
    (
        this->size(),
        valueInverse,
        reinterpret_cast<double*>(this->data())
    );
}

// * * * * * * * * * * * * * * * Ostream Operator  * * * * * * * * * * * * * //

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

// #include "FieldFunctions.C"

// * * * * * * * * * * * *  Explicit instantiations * * * * * * * * * * * *  //

template class Foam::cpuField<Foam::scalar>;
template class Foam::cpuField<Foam::vector>;

#endif

// ************************************************************************* //

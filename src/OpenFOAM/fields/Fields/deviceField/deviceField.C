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

#include <cstdio>
#include <cmath>

#include "deviceField.H"

#ifdef have_cuda
template<class Type> Foam::deviceFieldExecutor Foam::deviceField<Type>::exec_ = cudaFieldExecutor();
#else
template<class Type> Foam::deviceFieldExecutor Foam::deviceField<Type>::exec_ = cpuFieldExecutor();
#endif

// * * * * * * * * * * * * * * * * Constructors  * * * * * * * * * * * * * * //

// * * * * * * * * * * * * * * * Member Functions  * * * * * * * * * * * * * //

template<class Type>
void Foam::deviceField<Type>::negate()
{
    std::visit([this](const auto& exec)
               { exec.template negate<Type>(*this); },
                 exec_);
}

//- Return a component field of the field
template<class Type>
Foam::tmp<Foam::deviceField<typename Foam::deviceField<Type>::cmptType>>
Foam::deviceField<Type>::component(const label direction) const
{
    tmp<deviceField<cmptType>> tfldCmpt = tmp<deviceField<cmptType>>::New(this->size());
    deviceField<cmptType>& fldCmpt = tfldCmpt.ref();

    std::visit([this, &fldCmpt, direction](const auto& exec)
               { exec.template component<Type>(*this, fldCmpt, direction); },
                 exec_);

    return tfldCmpt;
}

template<class Type>
void Foam::deviceField<Type>::replace
(
    const label direction,
    const deviceField<typename Foam::deviceField<Type>::cmptType>& fldCmpt
)
{
    std::visit([this, &fldCmpt, direction](const auto& exec)
               { exec.template replace<Type>(*this, fldCmpt, direction); },
                 exec_);
}

template<class Type>
void Foam::deviceField<Type>::replace
(
    const label direction,
    const tmp<deviceField<typename Foam::deviceField<Type>::cmptType>> tfldCmpt
)
{
    this->replace(direction, tfldCmpt.ref());
}

//- Replace a component of the field with field
template<class Type>
void Foam::deviceField<Type>::replace
(
    const label direction,
    const scalar value
)
{
    std::visit([this, direction, value](const auto& exec)
               { exec.template replace<Type>(*this, direction, value); },
                 exec_);
}

//- Returns reciprocal of the field
template<class Type>
void Foam::deviceField<Type>::reciprocal()
{
    std::visit([this](const auto& exec)
               { exec.template reciprocal<Type>(*this); },
                 exec_);
}

// * * * * * * * * * * * * * * * Member Operators  * * * * * * * * * * * * * //

//- Assign from a primitive dictionary entry
template<class Type>
void Foam::deviceField<Type>::assign
(
    const entry& e,
    const label len
)
{
    if (len)
    {
        ITstream& is = e.stream();

        // Read first token
        token firstToken(is);

        if (firstToken.isWord("uniform"))
        {
            // Resize to expected length (or -1 : retain current length)
            if (len >= 0 && len != this->size()) // >= 0)
            {
                NotImplemented
                // this->resize_nocopy(len);
            }
            operator=(pTraits<Type>(is));
        }
        else if (firstToken.isWord("nonuniform"))
        {
            is >> static_cast<deviceList<Type>&>(*this);
            const label lenRead = this->size();

            // Check lengths
            if (len >= 0 && len != lenRead)
            {
                NotImplemented
                /* if (len < lenRead && allowConstructFromLargerSize)
                {
                    // Truncate the data
                    this->resize(len);

                    #ifdef FULLDEBUG
                    IOWarningInFunction(is)
                        << "Sizes do not match. Truncating " << lenRead
                        << " entries to " << len << endl;
                    #endif
                }
                else
                {
                    FatalIOErrorInFunction(is)
                        << "Size " << lenRead
                        << " is not equal to the expected length " << len
                        << exit(FatalIOError);
                } */
            }
        }
        else
        {
            FatalIOErrorInFunction(is)
                << "Expected keyword 'uniform' or 'nonuniform', found "
                << firstToken.info() << nl
                << exit(FatalIOError);
        }
    }
}

//- Copies data from one field to another already initialized
template<class Type>
void Foam::deviceField<Type>::operator=(const deviceField<Type>& fld)
{
    deviceList<Type>::operator=(fld);
}

//- Copies data from a temp field to another already initialized
template<class Type>
void Foam::deviceField<Type>::operator=(const tmp<deviceField>& rhs)
{
    if (this == &(rhs()))
    {
        return;  // Self-assignment is a no-op
    }
    //if movable: move instead of copying
    if (rhs.movable())
    {
       deviceField<Type>::operator=(std::move(rhs.ref()));
    }
    else
    {
        deviceList<Type>::operator=(rhs());
    }
}

//- Copies a constant value to the whole field
template<class Type>
void Foam::deviceField<Type>::operator=(const Type& value)
{
    deviceList<Type>::operator=(value);
}

//- Sums a field to field
template<class Type>
void Foam::deviceField<Type>::operator+=(const deviceField<Type>& fld)
{
    std::visit([this, &fld](const auto& exec)
               { exec.template add<Type>(*this, fld); },
                 exec_);
}

//- Sums a tmp field to field
template<class Type>
void Foam::deviceField<Type>::operator+=(const tmp<deviceField<Type>>& fld)
{
    this->operator+=(fld());
}

//- Subtracts a field from field
template<class Type>
void Foam::deviceField<Type>::operator-=(const deviceField<Type>& fld)
{
    std::visit([this, &fld](const auto& exec)
               { exec.template subtract<Type>(*this, fld); },
                 exec_);
}

//- Subtracts a tmp field from field
template<class Type>
void Foam::deviceField<Type>::operator-=(const tmp<deviceField<Type>>& fld)
{
    this->operator-=(fld());
}

//- Multiplies a field with field
template<class Type>
void Foam::deviceField<Type>::operator*=(const deviceField<scalar>& fld)
{
    std::visit([this, &fld](const auto& exec)
               { exec.template mul<Type>(*this, fld); },
                 exec_);
}

//- Multiplies a tmp field with field
template<class Type>
void Foam::deviceField<Type>::operator*=(const tmp<deviceField<scalar>>& fld)
{
    this->operator*=(fld());
}

//- Divides field by a field
template<class Type>
void Foam::deviceField<Type>::operator/=(const deviceField<scalar>& fld)
{
    std::visit([this, &fld](const auto& exec)
               { exec.template divide<Type>(*this, fld); },
                 exec_);
}

//- Divides field by a tmp field
template<class Type>
void Foam::deviceField<Type>::operator/=(const tmp<deviceField<scalar>>& fld)
{
    this->operator/=(fld());
}

//- Sums a scalar value to field
template<class Type>
void Foam::deviceField<Type>::operator+=(const Type& value)
{
    std::visit([this, &value](const auto& exec)
               { exec.template add<Type>(*this, value); },
                 exec_);
}

//- Subtracts a scalar value to field
template<class Type>
void Foam::deviceField<Type>::operator-=(const Type& value)
{
    this->operator+=(-value);
}

//- Multiplies field by a scalar value
template<class Type>
void Foam::deviceField<Type>::operator*=(const scalar& value)
{
    std::visit([this, &value](const auto& exec)
               { exec.template scale<Type>(*this, value); },
                 exec_);
}

//- Divides field by a scalar value
template<class Type>
void Foam::deviceField<Type>::operator/=(const scalar& value)
{
    this->operator*=(1.0/(static_cast<double>(value)));
}

// * * * * * * * * * * * * * * * Global Operators  * * * * * * * * * * * * * //

template<class Type>
Foam::tmp<Foam::deviceField<Type>> Foam::operator-
(
    const deviceField<Type>& tA
)
{
    tmp<deviceField<Type>> tC = tA.clone();
    tC.ref().negate();
    return tC;
}

template<class Type>
Foam::tmp<Foam::deviceField<Type>> Foam::operator+
(
    const deviceField<Type>& tA,
    const deviceField<Type>& tB
)
{
    tmp<deviceField<Type>> tC = tA.clone();
    tC.ref() += tB;
    return tC;
}

template<class Type>
Foam::tmp<Foam::deviceField<Type>> Foam::operator-
(
    const deviceField<Type>& tA,
    const deviceField<Type>& tB
)
{
    tmp<deviceField<Type>> tC = tA.clone();
    tC.ref() -= tB;
    return tC;
}

template<class Type>
Foam::tmp<Foam::deviceField<Type>> Foam::operator-
(
    const deviceField<Type>& tA,
    const scalar s
)
{
    tmp<deviceField<Type>> tC = tA.clone();
    tC.ref() -= s;
    return tC;
}

template<class Type>
Foam::tmp<Foam::deviceField<Type>> Foam::operator*
(
    const deviceField<Type>& tA,
    const scalar s
)
{
    tmp<deviceField<Type>> tC = tA.clone();
    tC.ref() *= s;
    return tC;
}

template<class Type>
Foam::tmp<Foam::deviceField<Type>> Foam::operator*
(
    const tmp<deviceField<Type>>& tA,
    const deviceField<scalar>& tB
)
{
    tmp<deviceField<Type>> tC = tA().clone();
    tC.ref() *= tB;
    return tC;
}

template<class Type>
Foam::tmp<Foam::deviceField<Type>> Foam::operator*
(
    const deviceField<Type>& tA,
    const deviceField<scalar>& tB
)
{
    tmp<deviceField<Type>> tC = tA.clone();
    tC.ref() *= tB;
    return tC;
}

template<class Type>
Foam::tmp<Foam::deviceField<Type>> Foam::operator*
(
    const scalar s,
    const deviceField<Type>& tA
)
{
    tmp<deviceField<Type>> tC = tA.clone();
    tC.ref() *= s;
    return tC;
}

template<class Type>
Foam::tmp<Foam::deviceField<Type>> Foam::operator+
(
    const tmp<deviceField<Type>>& tA,
    const scalar s
)
{
    tmp<deviceField<Type>> tC = tA().clone();
    tC.ref() += s;
    return tC;
}

template<class Type>
Foam::tmp<Foam::deviceField<Type>> Foam::operator/
(
    const deviceField<Type>& tA,
    const deviceField<scalar>& tB
)
{
    tmp<deviceField<Type>> tC = tA.clone();
    tC.ref() /= tB;
    return tC;
}

template<class Type>
Foam::tmp<Foam::deviceField<Type>> Foam::operator/
(
    const tmp<deviceField<Type>>& tA,
    const deviceField<scalar>& tB
)
{
    tmp<deviceField<Type>> tC = tA().clone();
    tC.ref() /= tB;
    return tC;
}

Foam::tmp<Foam::deviceField<Foam::scalar>> Foam::operator/
(
    const scalar& s,
    const deviceField<scalar>& tA
)
{
    tmp<deviceField<scalar>> tB = tA.clone();
    std::visit([s, &tB](const auto& exec)
               { exec.constDividedByField(s, tB.ref()); },
                 tA.exec());
    return tB;
}

Foam::tmp<Foam::deviceField<Foam::scalar>> Foam::operator&
(
    const deviceField<vector>& tA,
    const deviceField<vector>& tB
)
{
    tmp<deviceField<scalar>> tC = tmp<deviceField<scalar>>::New(tA.size());
    std::visit([&tC, &tB, &tA](const auto& exec)
               { exec.innerVec(tA,tB,tC.ref()); },
                 tA.exec());
    return tC;
}

// * * * * * * * * * * * * * * * Ostream Operator  * * * * * * * * * * * * * //

template<class Type>
Foam::Ostream& Foam::operator<<(Ostream& os, const deviceField<Type>& f)
{
    os << static_cast<const deviceList<Type>&>(f);
    return os;
}

template<class Type>
Foam::Ostream& Foam::operator<<(Ostream& os, const tmp<deviceField<Type>>& tf)
{
    os << tf();
    tf.clear();
    return os;
}

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

#include "deviceFieldFunctions.C"

// * * * * * * * * * * * *  Explicit instantiations * * * * * * * * * * * *  //

template class Foam::deviceField<Foam::scalar>;
template class Foam::deviceField<Foam::vector>;
template class Foam::deviceField<Foam::tensor>;

#define makeFieldUnaryGlobalOperator(deviceField, TypeA, Op)                  \
    template Foam::tmp<Foam::deviceField<Foam::TypeA>> Foam::operator Op (    \
        const Foam::deviceField<Foam::TypeA>& tA                              \
    );

#define makeFieldGlobalOperator(deviceField, TypeA, TypeB, Op)                \
    template Foam::tmp<Foam::deviceField<Foam::TypeA>> Foam::operator Op (    \
        const Foam::deviceField<Foam::TypeA>& tA,                             \
        const Foam::deviceField<Foam::TypeB>& tB                              \
    );

#define makeFieldGlobalOperator2(deviceField, TypeA, Op)                      \
    template Foam::tmp<Foam::deviceField<Foam::TypeA>> Foam::operator Op (    \
        const scalar s,                                                       \
        const Foam::deviceField<Foam::TypeA>& tA                              \
    );

#define makeFieldTypeGlobalOperator(deviceField, TypeA, Op)                      \
    template Foam::tmp<Foam::deviceField<Foam::TypeA>> Foam::operator Op (    \
        const Foam::deviceField<Foam::TypeA>& tA,                              \
        const scalar s                                                       \
    );

#define makeTmpFieldGlobalOperator(deviceField, TypeA, Op)                      \
    template Foam::tmp<Foam::deviceField<Foam::TypeA>> Foam::operator Op (    \
        const Foam::tmp<Foam::deviceField<Foam::TypeA>>& tA,                 \
        const scalar s                                                        \
    );

#define makeTmpFieldGlobalOperator2(deviceField, TypeA, TypeB, Op)                      \
    template Foam::tmp<Foam::deviceField<Foam::TypeA>> Foam::operator Op (    \
        const Foam::tmp<Foam::deviceField<Foam::TypeA>>& tA,                 \
        const Foam::deviceField<Foam::TypeB>& tB                              \
    );


template Foam::Ostream& Foam::operator<<(Foam::Ostream& os, const Foam::tmp<Foam::deviceField<Foam::scalar>>& tf);
template Foam::Ostream& Foam::operator<<(Foam::Ostream& os, const Foam::tmp<Foam::deviceField<Foam::vector>>& tf);
template Foam::Ostream& Foam::operator<<(Foam::Ostream& os, const Foam::tmp<Foam::deviceField<Foam::tensor>>& tf);

template Foam::Ostream& Foam::operator<<(Foam::Ostream& os, const Foam::deviceField<Foam::scalar>& f);
template Foam::Ostream& Foam::operator<<(Foam::Ostream& os, const Foam::deviceField<Foam::vector>& f);
template Foam::Ostream& Foam::operator<<(Foam::Ostream& os, const Foam::deviceField<Foam::tensor>& f);

makeFieldUnaryGlobalOperator(deviceField, scalar, -)
makeFieldUnaryGlobalOperator(deviceField, vector, -)
makeFieldUnaryGlobalOperator(deviceField, tensor, -)

makeFieldGlobalOperator(deviceField, scalar, scalar, +)
makeFieldGlobalOperator(deviceField, vector, vector, +)
makeFieldGlobalOperator(deviceField, tensor, tensor, +)

makeFieldGlobalOperator(deviceField, scalar, scalar, -)
makeFieldGlobalOperator(deviceField, vector, vector, -)
makeFieldGlobalOperator(deviceField, tensor, tensor, -)

makeFieldGlobalOperator(deviceField, scalar, scalar, *)
makeFieldGlobalOperator(deviceField, vector, scalar, *)
makeFieldGlobalOperator(deviceField, tensor, scalar, *)

makeFieldGlobalOperator(deviceField, scalar, scalar, /)
makeFieldGlobalOperator(deviceField, vector, scalar, /)
makeFieldGlobalOperator(deviceField, tensor, scalar, /)

makeFieldGlobalOperator2(deviceField, scalar, *)
makeFieldGlobalOperator2(deviceField, vector, *)
makeFieldGlobalOperator2(deviceField, tensor, *)

makeTmpFieldGlobalOperator(deviceField, scalar, +)
makeTmpFieldGlobalOperator(deviceField, vector, +)
makeTmpFieldGlobalOperator(deviceField, tensor, +)

makeFieldTypeGlobalOperator(deviceField, scalar, -)
makeFieldTypeGlobalOperator(deviceField, vector, -)
makeFieldTypeGlobalOperator(deviceField, tensor, -)

makeFieldTypeGlobalOperator(deviceField, scalar, *)
makeFieldTypeGlobalOperator(deviceField, vector, *)
makeFieldTypeGlobalOperator(deviceField, tensor, *)

makeTmpFieldGlobalOperator2(deviceField, scalar, scalar, *)
makeTmpFieldGlobalOperator2(deviceField, vector, scalar, *)
makeTmpFieldGlobalOperator2(deviceField, tensor, scalar, *)

makeTmpFieldGlobalOperator2(deviceField, scalar, scalar, /)
makeTmpFieldGlobalOperator2(deviceField, vector, scalar, /)
makeTmpFieldGlobalOperator2(deviceField, tensor, scalar, /)
// ************************************************************************* //

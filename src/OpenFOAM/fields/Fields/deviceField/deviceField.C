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

    // for (label celli = 0; celli < this->size(); ++celli)
    // {
    //    this->v_[celli] = -this->v_[celli];
    // }
}

//- Perform dot product between two fields
template<class Type>
double Foam::deviceField<Type>::dot(const deviceField<Type>& fld) const
{
    scalar result;
    std::visit([this, &fld, &result](const auto& exec)
               { exec.template dot<Type>(*this, fld, result); },
                 exec_);
    return result;

    /* double result = 0;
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
    return result; */
}

// y = alpha * x + y
template<class Type>
void Foam::deviceField<Type>::axpy(const scalar alpha, const deviceField<Type>& fld)
{
    std::visit([this, &fld, alpha](const auto& exec)
               { exec.template axpy<Type>(*this, fld, alpha); },
                 exec_);

    /* label nComps = pTraits<Type>::nComponents;
    const double * fldX = reinterpret_cast<const double*>(fld.cdata());
    double * fldY = reinterpret_cast<double*>(this->data());
    for (int celli = 0; celli < nComps*this->size(); ++celli)
    {
        fldY[celli] += alpha*fldX[celli];
    } */
}

// y = x + beta * y
template<class Type>
void Foam::deviceField<Type>::aypx(const scalar beta, const deviceField<Type>& fld)
{
    std::visit([this, &fld, beta](const auto& exec)
               { exec.template aypx<Type>(*this, fld, beta); },
                 exec_);

    /* label nComps = pTraits<Type>::nComponents;
    const double* fldX = reinterpret_cast<const double*>(fld.cdata());
    double* fldY = reinterpret_cast<double*>(this->data());
    for (int celli = 0; celli < nComps*this->size(); ++celli)
    {
        fldY[celli] *= beta;
        fldY[celli] += fldX[celli];
    }
    return; */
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

    /* label nComps = pTraits<Type>::nComponents;
    const double* src = reinterpret_cast<const double*>(this->cdata());
    double* dest = reinterpret_cast<double*>(tres.ref().data());
    for (int celli = 0; celli < this->size(); ++celli)
    {
        dest[celli] = src[nComps*celli + direction];
    }*/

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

    /* label nComps = pTraits<Type>::nComponents;
    const double* src = reinterpret_cast<const double*>(fldCmpt.cdata());
    double* dest = reinterpret_cast<double*>(this->data());
    for (int celli = 0; celli < this->size(); ++celli)
    {
        dest[nComps*celli + direction] = src[celli];
    }*/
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

    /* label nComps = pTraits<Type>::nComponents;
    scalar* fld = reinterpret_cast<scalar*>(this->data());

    for (label celli=0; celli<this->size(); ++celli)
    {
        fld[direction + nComps*celli] = value;
    } */
}

// Return the L1 norm of the field
template<class Type>
Foam::scalar Foam::deviceField<Type>::normL1() const
{
    scalar result;
    std::visit([this, &result](const auto& exec)
               { exec.template normL1<Type>(*this, result); },
                 exec_);
    return result;

    /* label nComps = pTraits<Type>::nComponents;
    const double* fld = reinterpret_cast<const double*>(this->cdata());
    scalar result = 0;
    for (int celli = 0; celli < this->size(); ++celli)
    {
        for (int cmpt = 0; cmpt < nComps; ++cmpt)
        {
            result += std::abs(fld[celli*nComps + cmpt]);
        }
    }
    return result; */
}

// Return the average of the field elements
template<class Type>
Type Foam::deviceField<Type>::average() const
{
    Type result;
    std::visit([this, &result](const auto& exec)
               { exec.template average<Type>(*this, result); },
                 exec_);
    return result;

    /* Type temp = Zero;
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
    return temp; */
}

// Return the average of the field elements
template<class Type>
Type Foam::deviceField<Type>::sum() const
{
    Type result;
    std::visit([this, &result](const auto& exec)
               { exec.template sum<Type>(*this, result); },
                 exec_);
    return result;

    /* Type temp = Zero;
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
    return temp; */
}

//- Returns reciprocal of the field
template<class Type>
void Foam::deviceField<Type>::reciprocal()
{
    std::visit([this](const auto& exec)
               { exec.template reciprocal<Type>(*this); },
                 exec_);

    /* label nComps = pTraits<Type>::nComponents;
    scalar* v = reinterpret_cast<scalar*>(this->data());

    for (label celli=0; celli<this->size(); ++celli)
    {
        for (label cmpt=0; cmpt<nComps; ++cmpt)
        {
            v[cmpt + nComps*celli] = 1.0 / (v[cmpt + nComps*celli] + 1.e-20);
        }
    }*/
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

    /*for (label celli=0; celli<this->size(); ++celli)
    {
        (*this)[celli] += fld[celli];
    }*/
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

    /* for (label celli=0; celli<this->size(); ++celli)
    {
        (*this)[celli] -= fld[celli];
    }*/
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

    /* for (label celli=0; celli<this->size(); ++celli)
    {
        (*this)[celli] *= fld[celli];
    }*/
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

    /* label nComps = pTraits<Type>::nComponents;
    const double* fldPtr = reinterpret_cast<const double*>(fld.cdata());
    double* result = reinterpret_cast<double*>(this->data());
    for (int celli = 0; celli < this->size(); ++celli)
    {
        for (int cmpt = 0; cmpt < nComps; ++ cmpt)
        {
            result[nComps*celli + cmpt] /= fldPtr[celli];
        }
    }*/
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

    /*label nComps = pTraits<Type>::nComponents;
    const double* offset = reinterpret_cast<const double*>(&value);
    double* result = reinterpret_cast<double*>(this->data());
    for (int celli = 0; celli < this->size(); ++celli)
    {
        for (int cmpt = 0; cmpt < nComps; ++cmpt)
        {
            result[cmpt + nComps*celli] += offset[cmpt];
        }
    }*/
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

    /*label nComps = pTraits<Type>::nComponents;
    const double scalingFactor = static_cast<double>(value);
    double* result = reinterpret_cast<double*>(this->data());
    for (int celli = 0; celli < nComps*this->size(); ++celli)
    {
        result[celli] *= scalingFactor;
    }*/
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
    deviceField<Type>& tA
)
{
    tA.negate();
    return tA;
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
               { exec.template neg<Type>(tA, tBRef); },
                 tA.exec());
    return tB;
};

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

// #include "FieldFunctions.C"

// * * * * * * * * * * * *  Explicit instantiations * * * * * * * * * * * *  //

template class Foam::deviceField<Foam::scalar>;
template class Foam::deviceField<Foam::vector>;
template class Foam::deviceField<Foam::tensor>;

#define makeFieldUnaryGlobalOperator(deviceField, TypeA, Op)                  \
    template Foam::tmp<Foam::deviceField<Foam::TypeA>> Foam::operator Op (    \
        Foam::deviceField<Foam::TypeA>& tA                                    \
    );

#define makeFieldGlobalOperator(deviceField, TypeA, TypeB, Op)                \
    template Foam::tmp<Foam::deviceField<Foam::TypeA>> Foam::operator Op (    \
        const Foam::deviceField<Foam::TypeA>& tA,                             \
        const Foam::deviceField<Foam::TypeB>& tB                              \
    );

#define makeFieldLerp(Type)                                      \
    template Foam::tmp<Foam::deviceField<Foam::Type>> Foam::lerp \
    (                                                            \
        const Foam::deviceField<Foam::Type>& tA,                 \
        const Foam::deviceField<Foam::Type>& tB,                 \
        const Foam::deviceField<Foam::scalar>& tC                \
    );

#define makeFieldNeg(Type)                                      \
    template Foam::tmp<Foam::deviceField<Foam::Type>> Foam::neg \
    (                                                           \
        const Foam::deviceField<Foam::Type>& tA                 \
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

makeFieldLerp(scalar)
makeFieldLerp(vector)
makeFieldLerp(tensor)

makeFieldNeg(scalar)
makeFieldNeg(vector)
makeFieldNeg(tensor)

// ************************************************************************* //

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

#ifdef have_cuda
// ************************************************************************* //

// #include "FieldMapper.H"
// #include "FieldM.H"
// #include "dictionary.H"
// #include "contiguous.H"
// #include "mapDistributeBase.H"
#include "cudaField.H"
#include "cudaFields.cuh"
#include "kernels.H"
#include "zero.H"
#include "global.cuh"

// * * * * * * * * * * * * * * * * CUDA Kernels  * * * * * * * * * * * * * * //

template<int nComps>
__global__
void cudaComputeAypx
(
    const int            size,
    const double         beta,
    const double * const fldX,
          double * const fldY
)
{
    int celli = blockIdx.x * blockDim.x + threadIdx.x;
    if (celli < size*nComps)
    {
        fldY[celli] *= beta;
        fldY[celli] += fldX[celli];
    }
}

// * * * * * * * * * * * * * * Static Data Members * * * * * * * * * * * * * //

// * * * * * * * * * * * * * * * * Constructors  * * * * * * * * * * * * * * //

// * * * * * * * * * * * * * * * Member Functions  * * * * * * * * * * * * * //

//- Perform dot product between two fields
template<class Type>
double Foam::cudaField<Type>::dot(const cudaField<Type>& fld) const
{
    scalar result = 0;
    cudaField<scalar> temp(1);
    temp.copyIn(&result);
    kernels::computeDot<pTraits<Type>::nComponents>
    (
        fld.size(),
        reinterpret_cast<const double*>(this->cdata()),
        reinterpret_cast<const double*>(fld.cdata()),
        reinterpret_cast<double*>(temp.data())
    );
    deviceSynchronize();
    temp.copyOut(&result);
    return result;
}

// y = alpha * x + y
template<class Type>
void Foam::cudaField<Type>::axpy(const scalar alpha, const cudaField<Type>& x)
{
    kernels::computeAxpy<pTraits<Type>::nComponents>
    (
        this->size(),
        alpha,
        reinterpret_cast<const double*>(x.cdata()),
        reinterpret_cast<double*>(this->data())
    );
    deviceSynchronize();
    return;
}

// y = x + beta * y
template<class Type>
void Foam::cudaField<Type>::aypx(const scalar beta, const cudaField<Type>& x)
{
    int numBlocks = this->size()*pTraits<Type>::nComponents / NUM_THREADS_PER_BLOCK + 1;
    cudaComputeAypx<pTraits<Type>::nComponents><<<numBlocks, NUM_THREADS_PER_BLOCK>>>
    (
        this->size(),
        beta,
        reinterpret_cast<const double*>(x.cdata()),
        reinterpret_cast<double*>(this->data())
    );
    deviceSynchronize();
    return;
}

//- Return a component field of the field
template<class Type>
Foam::tmp<Foam::cudaField<typename Foam::cudaField<Type>::cmptType>>
Foam::cudaField<Type>::component(const label direction) const
{
    auto tres = tmp<cudaField<cmptType>>::New(this->size());
    kernels::extractComponent<pTraits<Type>::nComponents>
    (
        direction,
        this->size(),
        reinterpret_cast<const double*>(this->cdata()),
        reinterpret_cast<double*>(tres.ref().data())
    );
    deviceSynchronize();
    return tres;
}

//- Replace a component of the field with field
template<class Type>
void Foam::cudaField<Type>::replace
(
    const label direction,
    const cudaField<typename Foam::cudaField<Type>::cmptType>&fldCmpt
)
{
    kernels::replaceComponent<pTraits<Type>::nComponents>
    (
        direction,
        this->size(),
        reinterpret_cast<const double*>(fldCmpt.cdata()),
        reinterpret_cast<double*>(this->data())
    );
    deviceSynchronize();
    return;
}

// Return the L1 norm of the field
template<class Type>
Foam::scalar Foam::cudaField<Type>::normL1() const
{
    scalar result = 0;
    cudaField<scalar> temp(1);
    temp.copyIn(&result);
    kernels::computeNormL1<pTraits<Type>::nComponents>
    (
        this->size(),
        reinterpret_cast<const double*>(this->cdata()),
        reinterpret_cast<double*>(temp.data())
    );
    deviceSynchronize();
    temp.copyOut(&result);
    return result;
}

// Return the average of the field elements
template<class Type>
Type Foam::cudaField<Type>::average() const
{
    Type result = Zero;
    cudaField<Type> temp(1);
    temp.copyIn(&result);
    kernels::computeAverage<pTraits<Type>::nComponents>
    (
        this->size(),
        reinterpret_cast<const double*>(this->cdata()),
        reinterpret_cast<double*>(temp.data())
    );
    deviceSynchronize();
    temp.copyOut(&result);
    return result;
}

//- Returns reciprocal of the field
template<class Type>
Foam::tmp<Foam::cudaField<Type>> Foam::cudaField<Type>::reciprocal() const
{
    tmp<cudaField<Type>> tempFld(this->size());
    kernels::computeReciprocal<pTraits<Type>::nComponents>
    (
        this->size(),
        reinterpret_cast<const double*>(this->cdata()),
        reinterpret_cast<double*>(tempFld.ref().data())
    );
    deviceSynchronize();
    return tempFld;
}

// * * * * * * * * * * * * * * * Member Operators  * * * * * * * * * * * * * //

//- Copies data from one field to another already initialized
template<class Type>
void Foam::cudaField<Type>::operator=(const cudaField<Type>& fld)
{
    cudaList<Type>::operator=(fld);
}

//- Copies a constant value to the whole field
template<class Type>
void Foam::cudaField<Type>::operator=(Type& value)
{
    cudaList<Type>::operator=(value);
}

//- Sums a field to field
template<class Type>
void Foam::cudaField<Type>::operator+=(const cudaField<Type>& fld)
{
    kernels::computeUnarySumField<pTraits<Type>::nComponents>
    (
        this->size(),
        reinterpret_cast<const double*>(fld.cdata()),
        reinterpret_cast<double*>(this->data())
    );
    deviceSynchronize();
}

//- Sums a tmp field to field
template<class Type>
void Foam::cudaField<Type>::operator+=(const tmp<cudaField<Type>>& fld)
{
    kernels::computeUnarySumField<pTraits<Type>::nComponents>
    (
        this->size(),
        reinterpret_cast<const double*>(fld.ref().cdata()),
        reinterpret_cast<double*>(this->data())
    );
    deviceSynchronize();
}

//- Subtracts a field from field
template<class Type>
void Foam::cudaField<Type>::operator-=(const cudaField<Type>& fld)
{
    kernels::computeUnarySubtractionField<pTraits<Type>::nComponents>
    (
        this->size(),
        reinterpret_cast<const double*>(fld.cdata()),
        reinterpret_cast<double*>(this->data())
    );
    deviceSynchronize();
}

//- Subtracts a tmp field from field
template<class Type>
void Foam::cudaField<Type>::operator-=(const tmp<cudaField<Type>>& fld)
{
    kernels::computeUnarySubtractionField<pTraits<Type>::nComponents>
    (
        this->size(),
        reinterpret_cast<const double*>(fld.ref().cdata()),
        reinterpret_cast<double*>(this->data())
    );
    deviceSynchronize();
}

//- Multiplies a field with field
template<class Type>
void Foam::cudaField<Type>::operator*=(const cudaField<Type>& fld)
{
    kernels::computeUnaryProductField<pTraits<Type>::nComponents>
    (
        this->size(),
        reinterpret_cast<const double*>(fld.cdata()),
        reinterpret_cast<double*>(this->data())
    );
    deviceSynchronize();
}

//- Multiplies a tmp field with field
template<class Type>
void Foam::cudaField<Type>::operator*=(const tmp<cudaField<Type>>& fld)
{
    kernels::computeUnaryProductField<pTraits<Type>::nComponents>
    (
        this->size(),
        reinterpret_cast<const double*>(fld.ref().cdata()),
        reinterpret_cast<double*>(this->data())
    );
    deviceSynchronize();
}

//- Divides field by a field
template<class Type>
void Foam::cudaField<Type>::operator/=(const cudaField<scalar>& fld)
{
    kernels::computeUnaryDivisionField<pTraits<Type>::nComponents>
    (
        this->size(),
        reinterpret_cast<const double*>(fld.cdata()),
        reinterpret_cast<double*>(this->data())
    );
    deviceSynchronize();
}

//- Divides field by a tmp field
template<class Type>
void Foam::cudaField<Type>::operator/=(const tmp<cudaField<scalar>>& fld)
{
    kernels::computeUnaryDivisionField<pTraits<Type>::nComponents>
    (
        this->size(),
        reinterpret_cast<const double*>(fld.ref().cdata()),
        reinterpret_cast<double*>(this->data())
    );
    deviceSynchronize();
}

//- Sums a scalar value to field
template<class Type>
void Foam::cudaField<Type>::operator+=(const Type& value)
{
    kernels::computeOffset<pTraits<Type>::nComponents>
    (
        this->size(),
        reinterpret_cast<const double*>(&value),
        reinterpret_cast<double*>(this->data())
    );
    deviceSynchronize();
}

//- Subtracts a scalar value to field
template<class Type>
void Foam::cudaField<Type>::operator-=(const Type& value)
{
    Type valueReciprocal = -value;
    kernels::computeOffset<pTraits<Type>::nComponents>
    (
        this->size(),
        reinterpret_cast<const double*>(&valueReciprocal),
        reinterpret_cast<double*>(this->data())
    );
    deviceSynchronize();
}

//- Multiplies field by a scalar value
template<class Type>
void Foam::cudaField<Type>::operator*=(const scalar& value)
{
    kernels::computeScaling<pTraits<Type>::nComponents>
    (
        this->size(),
        static_cast<double>(value),
        reinterpret_cast<double*>(this->data())
    );
    deviceSynchronize();
}

//- Divides field by a scalar value
template<class Type>
void Foam::cudaField<Type>::operator/=(const scalar& value)
{
    const double valueInverse = 1.0/(static_cast<double>(value));
    kernels::computeScaling<pTraits<Type>::nComponents>
    (
        this->size(),
        valueInverse,
        reinterpret_cast<double*>(this->data())
    );
    deviceSynchronize();
}

// * * * * * * * * * * * * * * * Ostream Operator  * * * * * * * * * * * * * //

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

// #include "FieldFunctions.C"

// * * * * * * * * * * * *  Explicit instantiations * * * * * * * * * * * *  //

template class Foam::cudaField<Foam::scalar>;
template class Foam::cudaField<Foam::vector>;

// ************************************************************************* //

#endif

// ************************************************************************* //

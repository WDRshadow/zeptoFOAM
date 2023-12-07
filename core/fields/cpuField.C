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
    return kernels::cpuDot<pTraits<Type>::nComponents>
    (
        fld.size(),
        (const double*) this->cdata(),
        (const double*) fld.cdata()
    );
}

// y = alpha * x + y
template<class Type>
void Foam::cpuField<Type>::axpy(const scalar alpha, const cpuField<Type>& x)
{
    kernels::cpuAxpy<pTraits<Type>::nComponents>
    (
        this->size(),
        alpha,
        (const double*) x.cdata(),
        (double*) this->data()
    );
    return;
}

// y = x + beta * y
template<class Type>
void Foam::cpuField<Type>::aypx(const scalar beta, const cpuField<Type>& x)
{
    kernels::cpuAypx<pTraits<Type>::nComponents>
    (
        this->size(),
        beta,
        (const double*) x.cdata(),
        (double*) this->data()
    );
    return;
}

//- Return a component field of the field
template<class Type>
Foam::tmp<Foam::cpuField<typename Foam::cpuField<Type>::cmptType>>
Foam::cpuField<Type>::component(const label direction) const
{
    auto tres = tmp<cpuField<cmptType>>::New(this->size());
    kernels::cpuComponent<pTraits<Type>::nComponents>
    (
        direction,
        this->size(),
        (const double*) this->cdata(),
        (double*) tres.ref().data()
    );
    return tres;
}

#endif

// * * * * * * * * * * * * * * * Member Operators  * * * * * * * * * * * * * //

//- Copies a constant value to the whole field
template<class Type>
void Foam::cpuField<Type>::operator=(Type& value)
{
    cpuList<Type>::operator=(value);
}


// * * * * * * * * * * * * * * * Ostream Operator  * * * * * * * * * * * * * //

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

// #include "FieldFunctions.C"

// * * * * * * * * * * * *  Explicit instantiations * * * * * * * * * * * *  //

template class Foam::cpuField<Foam::scalar>;
template class Foam::cpuField<Foam::vector>;

// ************************************************************************* //

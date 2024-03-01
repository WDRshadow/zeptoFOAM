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

Class
    Foam::cudaField

Description
    Generic templated field type.

SourceFiles
    FieldFunctions.H
    FieldFunctionsM.H
    FieldMapper.H
    FieldI.H
    FieldM.H
    Field.C
    FieldBase.C
    FieldFunctions.C
    FieldFunctionsM.C

\*---------------------------------------------------------------------------*/


// ************************************************************************* //

#ifndef cudaFoam_Field_H
#define cudaFoam_Field_H

#include "tmp.H"
#include "direction.H"
#include "labelList.H"
#include "keyType.H"
#include "scalarList.H"
#include "VectorSpace.H"
#include "Field.H"
#include "cudaList.H"

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

namespace Foam
{

// Forward Declarations
class FieldMapper;
class dictionary;
class entry;

template<class Type> class cudaField;
// template<class Type> class SubField;

// template<class Type> Ostream& operator<<(Ostream&, const Field<Type>&);
// template<class Type> Ostream& operator<<(Ostream&, const tmp<Field<Type>>&);


/*---------------------------------------------------------------------------*\
                           Class cudaField Declaration
\*---------------------------------------------------------------------------*/

template<class Type>
class cudaField
:
    public refCount,
    public cudaList<Type>
{
public:

    static const char* const typeName;

    //- Component type
    typedef typename pTraits<Type>::cmptType cmptType;

    // Static Member Functions

    // Constructors

        //- Construct given size and initial values of zero
        inline cudaField(const label size, const Foam::zero);

        //- Construct given size and given initial value
        inline cudaField(const label size, const Type value);

        //- Construct given size and initial values from array
        inline cudaField(const label size = 0, const Type* srcData = nullptr);

        //- Copy construct
        inline cudaField(const cudaField<Type>& fld);

        //- Copy construct, reuse
        inline cudaField(cudaField<Type>& fld, bool reuse);

        //- Clone
        inline tmp<cudaField<Type>> clone() const;

        //- Return a pointer to a new calculatedFvPatchFieldField created on
        //- freestore without setting patchField values
        template<class Type2>
        static tmp<cudaField<Type>> NewCalculatedType(const cudaField<Type2>& f)
        {
            return tmp<cudaField<Type>>::New(f.size());
        }
    // Member Functions

#ifdef have_cuda

        //- change the sign of all values of the field
        void negate();

        //- Perform dot product between two fields
        double dot(const cudaField<Type>& fld) const;

        // y = alpha * x + y
        void axpy(const scalar alpha, const cudaField<Type>& x);

        // y = x + beta * y
        void aypx(const scalar beta, const cudaField<Type>& x);

        //- Return a component field of the field
        tmp<cudaField<cmptType>> component(const label direction) const;

        //- Replace a component of the field with field
        void replace
        (
            const label direction,
            const cudaField<cmptType>&fldCmpt
        );

        //- Replace a component of the field with a tmp field
        void replace
        (
            const label direction,
            const tmp<cudaField<cmptType>> tfldCmpt
        );

        void replace
        (
            const label direction,
            const scalar value
        );

        // Return the L1 norm of the field
        scalar normL1() const;

        // Return the average of the field elements
        Type average() const;

        //- Compute the reciprocal of the field
        void reciprocal();

        // Return the sum of the field elements
        Type sum() const;

#endif

    // Member Operators

        //- Copies data from one field to another already initialized
        void operator=(const cudaField<Type>& fld);

        //- Copies a constant value to the whole field
        void operator=(const Type& value);

        //- Unary operators

        void operator+=(const cudaField<Type>& fld);
        void operator+=(const tmp<cudaField<Type>>& fld);

        void operator-=(const cudaField<Type>& fld);
        void operator-=(const tmp<cudaField<Type>>& fld);

        void operator*=(const cudaField<scalar>& fld);
        void operator*=(const tmp<cudaField<scalar>>& fld);

        void operator/=(const cudaField<scalar>& fld);
        void operator/=(const tmp<cudaField<scalar>>& fld);

        void operator+=(const Type& value);
        void operator-=(const Type& value);

        void operator*=(const scalar& value);
        void operator/=(const scalar& value);

    // IOstream operators

};

template<class Type>
tmp<cudaField<Type>> operator-
(
    cudaField<Type>&
);

template<class Type>
tmp<cudaField<Type>> operator+
(
    const cudaField<Type>&,
    const cudaField<Type>&
);

template<class Type>
tmp<cudaField<Type>> operator-
(
    const cudaField<Type>&,
    const cudaField<Type>&
);

template<class Type>
tmp<cudaField<Type>> operator*
(
    const cudaField<Type>&,
    const cudaField<scalar>&
);

template<class Type>
tmp<cudaField<Type>> operator/
(
    const cudaField<Type>&,
    const cudaField<scalar>&
);

template<class Type>
Ostream& operator<< (Ostream&, const cudaField<Type>&);

template<class Type>
Ostream& operator<< (Ostream&, const tmp<cudaField<Type>>&);


// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

} // End namespace Foam

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

#include "cudaFieldI.H"
// #include "FieldFunctions.H"


// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

#endif

// ************************************************************************* //

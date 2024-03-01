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
    Foam::cpuField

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

#ifndef cpuFoam_Field_H
#define cpuFoam_Field_H

#include "tmp.H"
#include "direction.H"
#include "labelList.H"
#include "keyType.H"
#include "scalarList.H"
#include "VectorSpace.H"
#include "Field.H"
#include "cpuList.H"

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

namespace Foam
{

// Forward Declarations
class FieldMapper;
class dictionary;
class entry;

template<class Type> class cpuField;
// template<class Type> class SubField;

// template<class Type> Ostream& operator<<(Ostream&, const Field<Type>&);
// template<class Type> Ostream& operator<<(Ostream&, const tmp<Field<Type>>&);


/*---------------------------------------------------------------------------*\
                           Class cpuField Declaration
\*---------------------------------------------------------------------------*/

template<class Type>
class cpuField
:
    public refCount,
    public cpuList<Type>
{
public:

    static const char* const typeName;

    //- Component type
    typedef typename pTraits<Type>::cmptType cmptType;

    // Static Member Functions

    // Constructors

        //- Construct given size and initial values of zero
        inline cpuField(const label size, const Foam::zero);

        //- Construct given size and given initial value
        inline cpuField(const label size, const Type value);

        //- Construct given size and initial values from array
        inline cpuField(const label size = 0, const Type* srcData = nullptr);

        //- Copy construct
        inline cpuField(const cpuField<Type>& fld);

        //- Copy construct, reuse
        inline cpuField(cpuField<Type>& fld, bool reuse);

        //- Clone
        inline tmp<cpuField<Type>> clone() const;

        //- Returns reciprocal of the field
        tmp<cpuField<Type>> reciprocal() const;

        //- Return a pointer to a new calculatedFvPatchFieldField created on
        //- freestore without setting patchField values
        template<class Type2>
        static tmp<cpuField<Type>> NewCalculatedType(const cpuField<Type2>& f)
        {
            return tmp<cpuField<Type>>::New(f.size());
        }

    // Member Functions

#ifndef have_cuda

        //- change the sign of all values of the field
        void negate();

        //- Compute the reciprocal of the field
        void reciprocal();

        //- Perform dot product between two fields
        double dot(const cpuField<Type>& fld) const;

        // y = alpha * x + y
        void axpy(const scalar alpha, const cpuField<Type>& x);

        // y = x + beta * y
        void aypx(const scalar beta, const cpuField<Type>& x);

        //- Return a component field of the field
        tmp<cpuField<cmptType>> component(const label direction) const;

        //- Replace a component of the field with a field
        void replace
        (
            const label direction,
            const cpuField<cmptType>& fldCmpt
        );

        //- Replace a component of the field with a tmp field
        void replace
        (
            const label direction,
            const tmp<cpuField<cmptType>> tfldCmpt
        );

        //- Replace a component of the field with a field
        void replace
        (
            const label direction,
            const scalar value
        );

        // Return the L1 norm of the field
        scalar normL1() const;

        // Return the average of the field elements
        Type average() const;

        // Return the average of the field elements
        Type sum() const;
#endif

    // Member Operators

        //- Copies data from one field to another already initialized
        void operator=(const cpuField<Type>& fld);

        //- Copies a constant value to the whole field
        void operator=(const Type& value);

        //- Unary operators

        void operator+=(const cpuField<Type>& fld);
        void operator+=(const tmp<cpuField<Type>>& fld);

        void operator-=(const cpuField<Type>& fld);
        void operator-=(const tmp<cpuField<Type>>& fld);

        void operator*=(const cpuField<scalar>& fld);
        void operator*=(const tmp<cpuField<scalar>>& fld);

        void operator/=(const cpuField<scalar>& fld);
        void operator/=(const tmp<cpuField<scalar>>& fld);

        void operator+=(const Type& value);
        void operator-=(const Type& value);

        void operator*=(const scalar& value);
        void operator/=(const scalar& value);
};

template<class Type>
tmp<cpuField<Type>> operator-
(
    cpuField<Type>&
);

template<class Type>
tmp<cpuField<Type>> operator+
(
    const cpuField<Type>&,
    const cpuField<Type>&
);

template<class Type>
tmp<cpuField<Type>> operator-
(
    const cpuField<Type>&,
    const cpuField<Type>&
);

template<class Type>
tmp<cpuField<Type>> operator*
(
    const cpuField<Type>&,
    const cpuField<scalar>&
);

template<class Type>
tmp<cpuField<Type>> operator/
(
    const cpuField<Type>&,
    const cpuField<scalar>&
);

template<class Type>
Ostream& operator<< (Ostream&, const cpuField<Type>&);

template<class Type>
Ostream& operator<< (Ostream&, const tmp<cpuField<Type>>&);


// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

} // End namespace Foam

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

#include "cpuFieldI.H"
// #include "FieldFunctions.H"


// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

#endif

// ************************************************************************* //

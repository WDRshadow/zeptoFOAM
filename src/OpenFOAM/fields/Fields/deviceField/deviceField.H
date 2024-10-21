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

Class
    Foam::deviceField

Description
    Generic templated field type.

SourceFiles
    deviceField.C

\*---------------------------------------------------------------------------*/

#ifndef device_Field_H
#define device_Field_H

#include "tmp.H"
#include "direction.H"
#include "labelList.H"
#include "keyType.H"
#include "scalarList.H"
#include "VectorSpace.H"
#include "Field.H"
#include "deviceList.H"
#include "deviceFieldExecutor.H"

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

namespace Foam
{

// Forward Declarations
class FieldMapper;
class dictionary;
class entry;

template<class Type> class deviceField;


/*---------------------------------------------------------------------------*\
                           Class deviceField Declaration
\*---------------------------------------------------------------------------*/

template<class Type>
class deviceField
:
    public refCount,
    public deviceList<Type>
{
private:

    // Executor associated with the deviceField. (CPU, GPU, openMP, etc.)
    static deviceFieldExecutor exec_;

public:

    static const char* const typeName;

    //- Component type
    typedef typename pTraits<Type>::cmptType cmptType;

    // Static Member Functions

    // Constructors

        //- Construct given size and initial values of zero
        inline deviceField(const label size, const Foam::zero);

        //- Construct given size and given initial value
        inline deviceField(const label size, const Type value);

        //- Construct given size and initial values from array
        inline deviceField(const label size = 0, const Type* srcData = nullptr);

        //- Copy construct
        inline deviceField(const deviceField<Type>& fld);

        //- Copy construct, reuse
        inline deviceField(deviceField<Type>& fld, bool reuse);

        //- Clone
        inline tmp<deviceField<Type>> clone() const;

        //- Returns reciprocal of the field
        tmp<deviceField<Type>> reciprocal() const;

        //- Return a pointer to a new calculatedFvPatchFieldField created on
        //- freestore without setting patchField values
        template<class Type2>
        static tmp<deviceField<Type>> NewCalculatedType(const deviceField<Type2>& f)
        {
            return tmp<deviceField<Type>>::New(f.size());
        }

    //- Desctructor
        virtual ~deviceField() {};

    // Member Functions

        //- Assign from a primitive dictionary entry with the following
        //- behaviour:
        //  - If len == 0 : a no-op
        //  - If len < 0  : no size checking
        //  - If len > 0  : check the size is that of the field.
        //                  resizing not implemented yet.
        void assign(const entry& e, const label len = -1);

        //- change the sign of all values of the field in-place
        void negate();

        //- Compute the reciprocal of the field in-place
        void reciprocal();

        //- Return a component field of the field
        tmp<deviceField<cmptType>> component(const label direction) const;

        //- Replace a component of the field with a field
        void replace
        (
            const label direction,
            const deviceField<cmptType>& fldCmpt
        );

        //- Replace a component of the field with a tmp field
        void replace
        (
            const label direction,
            const tmp<deviceField<cmptType>> tfldCmpt
        );

        //- Replace a component of the field with a field
        void replace
        (
            const label direction,
            const scalar value
        );

        // Return reference to executor
        const deviceFieldExecutor& exec() const
        {
            return exec_;
        }

    // Member Operators

        //- Copies data from one field to another already initialized
        void operator=(const deviceField<Type>& fld);
        void operator=(const tmp<deviceField<Type>>& fld);

        //- Move assignment
        inline void operator=(deviceField<Type>&& rhs);
        inline void operator=(deviceList<Type>&& rhs);

        //- Copies a constant value to the whole field
        void operator=(const Type& value);

        //- Unary operators

        void operator+=(const deviceField<Type>& fld);
        void operator+=(const tmp<deviceField<Type>>& fld);

        void operator-=(const deviceField<Type>& fld);
        void operator-=(const tmp<deviceField<Type>>& fld);

        void operator*=(const deviceField<scalar>& fld);
        void operator*=(const tmp<deviceField<scalar>>& fld);

        void operator/=(const deviceField<scalar>& fld);
        void operator/=(const tmp<deviceField<scalar>>& fld);

        void operator+=(const Type& value);
        void operator-=(const Type& value);

        void operator*=(const scalar& value);
        void operator/=(const scalar& value);
};

template<class Type>
tmp<deviceField<Type>> operator-
(
    const deviceField<Type>&
);

template<class Type>
tmp<deviceField<Type>> operator+
(
    const deviceField<Type>&,
    const deviceField<Type>&
);

template<class Type>
tmp<deviceField<Type>> operator-
(
    const deviceField<Type>&,
    const deviceField<Type>&
);

template<class Type>
tmp<deviceField<Type>> operator-
(
    const deviceField<Type>&,
    const scalar s
);

template<class Type>
tmp<deviceField<Type>> operator*
(
    const deviceField<Type>&,
    const deviceField<scalar>&
);

template<class Type>
tmp<deviceField<Type>> operator*
(
    const tmp<deviceField<Type>>&,
    const deviceField<scalar>&
);

template<class Type>
tmp<deviceField<Type>> operator*
(
    const deviceField<Type>&,
    const scalar s
);

template<class Type>
tmp<deviceField<Type>> operator*
(
    const scalar s,
    const deviceField<Type>&
);

template<class Type>
tmp<deviceField<Type>> operator+
(
    const tmp<deviceField<Type>>&,
    const scalar s
);

template<class Type>
tmp<deviceField<Type>> operator/
(
    const deviceField<Type>&,
    const deviceField<scalar>&
);

template<class Type>
tmp<deviceField<Type>> operator/
(
    const tmp<deviceField<Type>>&,
    const deviceField<scalar>&
);

tmp<deviceField<scalar>> operator/
(
    const scalar&,
    const deviceField<scalar>&
);

tmp<deviceField<scalar>> operator&
(
    const deviceField<vector>&,
    const deviceField<vector>&
);

template<class Type>
Ostream& operator<< (Ostream&, const deviceField<Type>&);

template<class Type>
Ostream& operator<< (Ostream&, const tmp<deviceField<Type>>&);


// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

} // End namespace Foam

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

#include "deviceFieldI.H"
#include "deviceFieldFunctions.H"


// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

#endif

// ************************************************************************* //

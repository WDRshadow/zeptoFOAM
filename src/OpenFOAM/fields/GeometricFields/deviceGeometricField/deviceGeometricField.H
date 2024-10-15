/*---------------------------------------------------------------------------*\
-------------------------------------------------------------------------------
    Copyright (C) 2023-2024 CINECA
    Copyright (C) 2011-2017 OpenFOAM Foundation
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
    deviceGeometricField

Description
    Generic GeometricField class.

SourceFiles
    deviceGeometricField.H
    deviceGeometricField.C
*/

#ifndef device_Geometric_Field_H
#define device_Geometric_Field_H


#include "GeometricBoundaryField.H"
#include "GeometricField.H"
#include "deviceBoundaryField.H"


namespace Foam
{

/*---------------------------------------------------------------------------*\
                Class deviceGeometricField Declaration
\*---------------------------------------------------------------------------*/

template <class Type, template<class> class PatchField, class GeoMesh>
class deviceGeometricField:
    public refCount
{

protected:

    // Pointer to mirror OpenFOAM field (if any)
    GeometricField<Type, PatchField, GeoMesh>* geometricField_;

    // Pointers to corresponding cpu data (if any)
    Type* srcCellData_;

    // Internal cell data
    deviceField<Type> internalField_;

    typedef deviceBoundaryField<Type,
        GeometricBoundaryField<Type, PatchField, GeoMesh>> deviceGeometricBoundaryField;

    // Boundary object
    deviceGeometricBoundaryField boundaryField_;

    //- Pointer to old time field
    mutable deviceGeometricField<Type, PatchField, GeoMesh>* field0Ptr_;

    //- Pointer to previous iteration (used for under-relaxation)
    mutable deviceGeometricField<Type, PatchField, GeoMesh>* fieldPrevIterPtr_;

    //- Current time index.
    //  Used to trigger the storing of the old-time value
    mutable label timeIndex_;

    // Field name
    word name_;

    // Pointer to the mesh object
    const deviceMesh& mesh_;

public:

    //- Runtime type information
    TypeName("deviceGeometricField");

    //- The value type the geometric field contains
    typedef Type value_type;

    //- Component type
    typedef typename pTraits<Type>::cmptType cmptType;

    //- Constructors

    //- constructor providing geometric field
    deviceGeometricField
    (
        const word& fieldName,
        const deviceMesh& mesh,
        GeometricField<Type, PatchField, GeoMesh>& volumeField
    );

    //- constructor providing pointer to data
    deviceGeometricField
    (
        const word& fieldName,
        const deviceMesh& mesh,
        Type* volumeField
    );

    //- constructor initialized with no assigned values
    deviceGeometricField
    (
        const word& fieldName,
        const deviceMesh& mesh,
        const word patchFieldType = "calculated"
    );

    //- constructor initialized with a constant value
    deviceGeometricField
    (
        const word& fieldName,
        const deviceMesh& mesh,
        const Type& value,
        const word patchFieldType = "calculated"
    );

    //- Clone
    inline tmp<deviceGeometricField<Type, PatchField, GeoMesh>> clone() const;

    //- copy constructor
    deviceGeometricField(const deviceGeometricField<Type, PatchField, GeoMesh>& vf);

    //- copy constructor from a tmp object
    deviceGeometricField(tmp<deviceGeometricField<Type, PatchField, GeoMesh>> tvf);

    //- copy constructor from a string and a tmp object
    deviceGeometricField(const word name, tmp<deviceGeometricField<Type, PatchField, GeoMesh>> tvf);

    //- Destructors

        //- Default destructor.
        ~deviceGeometricField();

    //- Member functions

    // Utility function used to obtain the field name
    const word& name() const
    {
        return name_;
    };

    void rename(const word& name)
    {
        name_ = name;
    }

    // Utility function used to obtain the mesh object used by the field
    const deviceMesh& mesh() const
    {
        return mesh_;
    };

    // This function returns a pointer to the mirror OpenFOAM field (if any)
    GeometricField<Type, PatchField, GeoMesh>& geometricField()
    {
        return *geometricField_;
    }

    // This function returns a pointer to the mirror OpenFOAM field (if any)
    const GeometricField<Type, PatchField, GeoMesh>& geometricField() const
    {
        return *geometricField_;
    }

    // This function returns a pointer to the corresponding cpu data (if any)
    Type * srcCellData()
    {
        return srcCellData_;
    };

    // This function returns a pointer to the corresponding cpu data (if any)
    Type const * srcCellData() const
    {
        return srcCellData_;
    };

    // This function returns a pointer to the array of the internal cell data
    const deviceField<Type>& internalField() const
    {
        return internalField_;
    };

    // This function returns a pointer to the array of the internal cell data
    deviceField<Type>& internalField()
    {
        return internalField_;
    };

    // This function returns a reference to the boundary object
    const deviceGeometricBoundaryField& boundaryField() const
    {
        return boundaryField_;
    };

    // This function returns a reference to the boundary object
    deviceGeometricBoundaryField& boundaryField()
    {
        return boundaryField_;
    };

    //- Return the time index of the field
    inline label timeIndex() const noexcept
    {
        return timeIndex_;
    };

    //- Write-access to the time index of the field
    inline label& timeIndex() noexcept
    {
        return timeIndex_;
    };

    // Replace the internal field and boundary field
    // with a provided deviceGeometricField
    void replace
    (
        const label direction,
        const deviceGeometricField<cmptType, PatchField, GeoMesh>& vf
    );

    // Replace the internal field and boundary field
    // with a constant value
    void replace
    (
        const label direction,
        const scalar value
    );

    //- Return a component field of the field
    tmp<deviceGeometricField<cmptType, PatchField, GeoMesh>> component(const label direction) const;

    //- Relax field (for steady-state solution).
    //  alpha = 1 : no relaxation
    //  alpha < 1 : relaxation
    //  alpha = 0 : do nothing
    void relax(const scalar alpha);

    //- Relax field (for steady-state solution).
    //  alpha is read from controlDict
    void relax();

    // Copies data in memory pool from OpenFOAM geometric field
    void copyIn(const GeometricField<Type, PatchField, GeoMesh>& fld);

    // Copies data in memory pool from array
    void copyIn(const Type* const fld);

    // Copies data from memory pool to OpenFOAM geometric volume field
    void copyOut(GeometricField<Type, PatchField, GeoMesh>& fld);

    // Copies data from memory pool to array
    void copyOut(Type* const fld);

    //- Store the old-time field
    void storeOldTimes() const;

    //- Store the old-time field
    void storeOldTime() const;

    //- Store the field as the previous iteration value
    void storePrevIter();

    //- Return previous iteration field
    const deviceGeometricField<Type, PatchField, GeoMesh>& prevIter() const;

    //- Does the field need a reference level for solution
    bool needReference() const;

    //- Correct boundary field
    void correctBoundaryConditions();

    //- Return non-const old time field
    const deviceGeometricField<Type, PatchField, GeoMesh>& oldTime() const;

    deviceGeometricField<Type, PatchField, GeoMesh>& oldTime();

    // Set a reference value for the field. This routine works for scalar fields
    // or for vector field but the refValue is the same for all the components.
    void setRefValue(label refCell, scalar refValue);

    // Reset to zero the field and the boundary patches
    void reset();

    //- Compute the reciprocal of a deviceGeometricField
    deviceGeometricField<Type, PatchField, GeoMesh>& reciprocal();

    // Member Operators

        //- Negate the field inplace. See notes in Field
        void negate();

        //- Copies data from one field to another already initialized
        void operator=(const deviceGeometricField<Type, PatchField, GeoMesh>& vf);

        //- Unary operators

        // Sum the input field to the internal field.
        void operator+=(const deviceGeometricField<Type, PatchField, GeoMesh>& vf);

        // Multiply the input value to the internal field.
        void operator+=(const scalar& vf);

        // Subtract the input field from the internal field.
        void operator-=(const deviceGeometricField<Type, PatchField, GeoMesh>& vf);

        // Multiply the input field to the internal field.
        void operator*=(const deviceGeometricField<scalar, PatchField, GeoMesh>& vf);

        // Multiply the input value to the internal field.
        void operator*=(const scalar& vf);

        // Divide the input field by the internal field.
        void operator/=(const deviceField<scalar>& fld);

        // Divide the input field by the internal field.
        void operator/=(const deviceGeometricField<scalar, PatchField, GeoMesh>& vf);
};

template <class Type, template<class> class PatchField, class GeoMesh>
tmp<deviceGeometricField<Type, PatchField, GeoMesh>> operator-
(
    const tmp<deviceGeometricField<Type, PatchField, GeoMesh>>&
);

template <class Type, template<class> class PatchField, class GeoMesh>
tmp<deviceGeometricField<Type, PatchField, GeoMesh>> operator+
(
    const deviceGeometricField<Type, PatchField, GeoMesh>&,
    const deviceGeometricField<Type, PatchField, GeoMesh>&
);

template <class Type, template<class> class PatchField, class GeoMesh>
tmp<deviceGeometricField<Type, PatchField, GeoMesh>> operator+
(
    const deviceGeometricField<Type, PatchField, GeoMesh>&,
    const tmp<deviceGeometricField<Type, PatchField, GeoMesh>>&
);

template <class Type, template<class> class PatchField, class GeoMesh>
tmp<deviceGeometricField<Type, PatchField, GeoMesh>> operator+
(
    const tmp<deviceGeometricField<Type, PatchField, GeoMesh>>&,
    const tmp<deviceGeometricField<Type, PatchField, GeoMesh>>&
);

template <class Type, template<class> class PatchField, class GeoMesh>
tmp<deviceGeometricField<Type, PatchField, GeoMesh>> operator+
(
    const tmp<deviceGeometricField<Type, PatchField, GeoMesh>>&,
    const scalar&
);

template <class Type, template<class> class PatchField, class GeoMesh>
tmp<deviceGeometricField<Type, PatchField, GeoMesh>> operator-
(
    const deviceGeometricField<Type, PatchField, GeoMesh>&,
    const deviceGeometricField<Type, PatchField, GeoMesh>&
);

template <class Type, template<class> class PatchField, class GeoMesh>
tmp<deviceGeometricField<Type, PatchField, GeoMesh>> operator-
(
    const deviceGeometricField<Type, PatchField, GeoMesh>&,
    const tmp<deviceGeometricField<Type, PatchField, GeoMesh>>&
);

template <class Type, template<class> class PatchField, class GeoMesh>
tmp<deviceGeometricField<Type, PatchField, GeoMesh>> operator-
(
    const tmp<deviceGeometricField<Type, PatchField, GeoMesh>>&,
    const tmp<deviceGeometricField<Type, PatchField, GeoMesh>>&
);

template <class Type, template<class> class PatchField, class GeoMesh>
tmp<deviceGeometricField<Type, PatchField, GeoMesh>> operator*
(
    const deviceGeometricField<Type, PatchField, GeoMesh>&,
    const scalar&
);

template <class Type, template<class> class PatchField, class GeoMesh>
tmp<deviceGeometricField<Type, PatchField, GeoMesh>> operator*
(
    const scalar&,
    const deviceGeometricField<Type, PatchField, GeoMesh>&
);

template <class Type, template<class> class PatchField, class GeoMesh>
tmp<deviceGeometricField<Type, PatchField, GeoMesh>> operator*
(
    const tmp<deviceGeometricField<Type, PatchField, GeoMesh>>&,
    const scalar&
);

template <class Type, template<class> class PatchField, class GeoMesh>
tmp<deviceGeometricField<Type, PatchField, GeoMesh>> operator*
(
    const scalar&,
    const tmp<deviceGeometricField<Type, PatchField, GeoMesh>>&
);

template <class Type, template<class> class PatchField, class GeoMesh>
tmp<deviceGeometricField<Type, PatchField, GeoMesh>> operator*
(
    const deviceGeometricField<Type, PatchField, GeoMesh>&,
    const deviceGeometricField<scalar, PatchField, GeoMesh>&
);

template <class Type, template<class> class PatchField, class GeoMesh>
tmp<deviceGeometricField<Type, PatchField, GeoMesh>> operator*
(
    const deviceGeometricField<scalar, PatchField, GeoMesh>&,
    const tmp<deviceGeometricField<Type, PatchField, GeoMesh>>&
);

template <class Type, template<class> class PatchField, class GeoMesh>
tmp<deviceGeometricField<Type, PatchField, GeoMesh>> operator*
(
    const tmp<deviceGeometricField<Type, PatchField, GeoMesh>>&,
    const deviceGeometricField<scalar, PatchField, GeoMesh>&
);

template <class Type, template<class> class PatchField, class GeoMesh>
tmp<deviceGeometricField<Type, PatchField, GeoMesh>> operator/
(
    const tmp<deviceGeometricField<Type, PatchField, GeoMesh>>&,
    const deviceGeometricField<scalar, PatchField, GeoMesh>&
);

template <class Type, template<class> class PatchField, class GeoMesh>
tmp<deviceGeometricField<Type, PatchField, GeoMesh>> operator/
(
    const tmp<deviceGeometricField<Type, PatchField, GeoMesh>>&,
    const tmp<deviceGeometricField<scalar, PatchField, GeoMesh>>&
);

template <class Type, template<class> class PatchField, class GeoMesh>
tmp<deviceGeometricField<Type, PatchField, GeoMesh>> operator*
(
    const tmp<deviceGeometricField<Type, PatchField, GeoMesh>>&,
    const tmp<deviceGeometricField<scalar, PatchField, GeoMesh>>&
);

template <template<class> class PatchField, class GeoMesh>
tmp<deviceGeometricField<scalar, PatchField, GeoMesh>> operator&
(
    const tmp<deviceGeometricField<vector, PatchField, GeoMesh>>&,
    const tmp<deviceGeometricField<vector, PatchField, GeoMesh>>&
);
// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

} // End namespace Foam

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

#include "deviceGeometricFieldFunctions.H"

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

#endif

// ************************************************************************* //

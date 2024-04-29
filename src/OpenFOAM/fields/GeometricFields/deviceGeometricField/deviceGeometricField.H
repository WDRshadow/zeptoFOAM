/*---------------------------------------------------------------------------*\
  =========                 |
  \\      /  F ield         | OpenFOAM: The Open Source CFD Toolbox
   \\    /   O peration     |
    \\  /    A nd           | www.openfoam.com
     \\/     M anipulation  |
-------------------------------------------------------------------------------
    Copyright (C) 2011-2016 OpenFOAM Foundation
    Copyright (C) 2017-2022 OpenCFD Ltd.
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
    deviceGeometricField

Description
    Generic GeometricField class.

SourceFiles
    deviceGeometricField.H
    deviceGeometricField.C
*/

#ifndef device_Geometric_Field_H
#define device_Geometric_Field_H

#include "volMesh.H"
#include "GeometricBoundaryField.H"
#include "fvPatchField.H"
#include "GeometricField.H"
#include "deviceBoundaryField.H"


namespace Foam
{

/*---------------------------------------------------------------------------*\
                Class deviceGeometricField Declaration
\*---------------------------------------------------------------------------*/

template <class Type, class GeoMesh>
class deviceGeometricField:
    public refCount
{

protected:

    // Pointer to mirror OpenFOAM field (if any)
    GeometricField<Type, fvPatchField, GeoMesh>* geometricField_;

    // Pointers to corresponding cpu data (if any)
    Type* srcCellData_;

    // Internal cell data
    deviceField<Type> internalField_;

    typedef deviceBoundaryField<Type,
        GeometricBoundaryField<Type, fvPatchField, GeoMesh>> deviceGeometricBoundaryField;

    // Boundary object
    deviceGeometricBoundaryField boundaryField_;

    //- Pointer to old time field
    mutable deviceGeometricField<Type, GeoMesh>* field0Ptr_;

    //- Current time index.
    //  Used to trigger the storing of the old-time value
    mutable label timeIndex_;

    // Field name
    word name_;

    // Pointer to the mesh object
    const deviceMesh& mesh_;

public:

    //- Component type
    typedef typename pTraits<T>::cmptType cmptType;

    //- Constructors

    //- constructor providing geometric field
    deviceGeometricField
    (
        const word& fieldName,
        const deviceMesh& mesh,
        GeometricField<Type, fvPatchField, GeoMesh>& volumeField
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
    inline tmp<deviceGeometricField<Type, GeoMesh>> clone() const;

    //- copy constructor
    deviceGeometricField(const deviceGeometricField<Type, GeoMesh>& vf);

    //- copy constructor from a tmp object
    deviceGeometricField(tmp<deviceGeometricField<Type, GeoMesh>> tvf);

    //- copy constructor from a string and a tmp object
    deviceGeometricField(const word name, tmp<deviceGeometricField<Type, GeoMesh>> tvf);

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
    GeometricField<Type, fvPatchField, GeoMesh>& geometricField()
    {
        return *geometricField_;
    }

    // This function returns a pointer to the mirror OpenFOAM field (if any)
    const GeometricField<Type, fvPatchField, GeoMesh>& geometricField() const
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
        const deviceGeometricField<cmptType, GeoMesh>& vf
    );

    // Replace the internal field and boundary field
    // with a constant value
    void replace
    (
        const label direction,
        const scalar value
    );

    //- Return a component field of the field
    tmp<deviceGeometricField<cmptType, GeoMesh>> component(const label direction) const;

    // Copies data in memory pool from OpenFOAM geometric field
    void copyIn(const GeometricField<Type, fvPatchField, GeoMesh>& fld);

    // Copies data in memory pool from array
    void copyIn(const Type* const fld);

    // Copies data from memory pool to OpenFOAM geometric volume field
    void copyOut(GeometricField<Type, fvPatchField, GeoMesh>& fld);

    // Copies data from memory pool to array
    void copyOut(T* const fld);

    //- Store the old-time field
    void storeOldTimes() const;

    //- Store the old-time field
    void storeOldTime() const;

    //- Does the field need a reference level for solution
    bool needReference() const;

    //- Correct boundary field
    void correctBoundaryConditions();

    //- Return non-const old time field
    const deviceGeometricField<Type, GeoMesh>& oldTime() const;

    deviceGeometricField<Type, GeoMesh>& oldTime();

    // Set a reference value for the field. This routine works for scalar fields
    // or for vector field but the refValue is the same for all the components.
    void setRefValue(label refCell, scalar refValue);

    // Reset to zero the field and the boundary patches
    void reset();

    //- Compute the reciprocal of a deviceVolumeField
    deviceGeometricField<Type, GeoMesh>& reciprocal();

    // Member Operators

        //- Copies data from one field to another already initialized
        void operator=(const deviceGeometricField<Type, GeoMesh>& vf);

        //- Unary operators

        // Sum the input field to the internal field.
        void operator+=(const deviceGeometricField<Type, GeoMesh>& vf);

        // Subtract the input field from the internal field.
        void operator-=(const deviceGeometricField<Type, GeoMesh>& vf);

        // Multiply the input field to the internal field.
        void operator*=(const deviceGeometricField<scalar, GeoMesh>& vf); // TODO

        void operator/=(const deviceField<scalar>& fld);

        void operator*=(const scalar& vf);
};

template <class Type, class GeoMesh>
tmp<deviceGeometricField<Type, GeoMesh>> operator-
(
    const tmp<deviceGeometricField<Type, GeoMesh>>&
);

template <class Type, class GeoMesh>
tmp<deviceGeometricField<Type, GeoMesh>> operator+
(
    const deviceGeometricField<Type, GeoMesh>&,
    const deviceGeometricField<Type, GeoMesh>&
);

template <class Type, class GeoMesh>
tmp<deviceGeometricField<Type, GeoMesh>> operator+
(
    const deviceGeometricField<Type, GeoMesh>&,
    const tmp<deviceGeometricField<Type, GeoMesh>>&
);

template <class Type, class GeoMesh>
tmp<deviceGeometricField<Type, GeoMesh>> operator+
(
    const tmp<deviceGeometricField<Type, GeoMesh>>&,
    const tmp<deviceGeometricField<Type, GeoMesh>>&
);

template <class Type, class GeoMesh>
tmp<deviceGeometricField<Type, GeoMesh>> operator-
(
    const deviceGeometricField<Type, GeoMesh>&,
    const deviceGeometricField<Type, GeoMesh>&
);

template <class Type, class GeoMesh>
tmp<deviceGeometricField<Type, GeoMesh>> operator-
(
    const deviceGeometricField<Type, GeoMesh>&,
    const tmp<deviceGeometricField<Type, GeoMesh>>&
);

template <class Type, class GeoMesh>
tmp<deviceGeometricField<Type, GeoMesh>> operator-
(
    const tmp<deviceGeometricField<Type, GeoMesh>>&,
    const tmp<deviceGeometricField<Type, GeoMesh>>&
);

template <class Type, class GeoMesh>
tmp<deviceGeometricField<Type, GeoMesh>> operator*
(
    const deviceGeometricField<Type, GeoMesh>&,
    const deviceGeometricField<scalar, GeoMesh>& // TODO
);

template <class Type, class GeoMesh>
tmp<deviceGeometricField<Type, GeoMesh>> operator*
(
    const deviceGeometricField<Type, GeoMesh>&,
    const scalar&
);

template <class Type, class GeoMesh>
tmp<deviceGeometricField<Type, GeoMesh>> operator*
(
    const deviceGeometricField<scalar, GeoMesh>&, // TODO
    const tmp<deviceGeometricField<Type, GeoMesh>>&
);

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

} // End namespace Foam

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

#endif

// ************************************************************************* //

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
    class deviceSurfaceField

Description
    Definition of the boundary patches for the mesh.
    This object contains the geometric description only.

SourceFiles
    deviceSurfaceField.H
    deviceSurfaceField.C
*/

#include "volMesh.H"
#include "fvPatchField.H"
#include "GeometricField.H"
#include "GeometricBoundaryField.H"
#include "surfaceFields.H"
#include "deviceBoundaryField.H"

#ifndef device_Surface_Field_H
#define device_Surface_Field_H

namespace Foam
{

/*---------------------------------------------------------------------------*\
                        Class deviceSurfaceField Declaration
\*---------------------------------------------------------------------------*/

template <typename T>
class deviceSurfaceField:
    public refCount
{

protected:

    // Pointer to mirror OpenFOAM field (if any)
    GeometricField<T, fvsPatchField, surfaceMesh>* surfaceField_;

    // Pointers to corresponding cpu data (if any)
    T* srcFaceData_;

    // Face data
    deviceField<T> internalField_;

    typedef deviceBoundaryField<T,
        GeometricBoundaryField<T, fvsPatchField, surfaceMesh>> deviceSurfaceBoundaryField;

    // Boundary object
    deviceSurfaceBoundaryField boundaryField_;

    //- Pointer to old time field
    mutable deviceSurfaceField<T>* field0Ptr_;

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

    // Default constructor (providing geometric field)
    deviceSurfaceField
    (
        const word& fieldName,
        const deviceMesh& mesh,
        GeometricField<T, fvsPatchField, surfaceMesh>& surfaceField
    );

    // Default constructor (providing pointer to data)
    deviceSurfaceField
    (
        const word& fieldName,
        const deviceMesh& mesh,
        T* surfaceField
    );

    // Default constructor (initialized with no assigned values)
    deviceSurfaceField
    (
        const word& fieldName,
        const deviceMesh& mesh,
        const word patchFieldType = "calculated"
    );

    // Default constructor (initialized with a constant value)
    deviceSurfaceField
    (
        const word& fieldName,
        const deviceMesh& mesh,
        const T& value,
        const word patchFieldType = "calculated"
    );

    //- copy constructor
    deviceSurfaceField(const deviceSurfaceField<T>& vf);

    //- copy constructor from a tmp object
    deviceSurfaceField(tmp<deviceSurfaceField<T>> tvf);

    //- copy constructor from a tmp object
    deviceSurfaceField(const word name, tmp<deviceSurfaceField<T>> tvf);

    //- Clone
    inline tmp<deviceSurfaceField<T>> clone() const;

    //- Destructors

        // Default destructor (Memory deletion)
        ~deviceSurfaceField();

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
    GeometricField<T, fvsPatchField, surfaceMesh>& surfaceField()
    {
        return *surfaceField_;
    }

    // This function returns a pointer to the corresponding cpu data (if any)
    T const * srcFaceData() const
    {
        return srcFaceData_;
    };

    // Get the pointer to the internal face values at current time step
    const deviceField<T>& internalField() const
    {
        return internalField_;
    };

    // Get the pointer to the internal face values at current time step
    deviceField<T>& internalField()
    {
        return internalField_;
    };

    // This function returns a reference to the boundary object
    const deviceSurfaceBoundaryField& boundaryField() const
    {
     return boundaryField_;
    };

    // This function returns a reference to the boundary object
    deviceSurfaceBoundaryField& boundaryField()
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

    // Replace the internal field and boundary field from an external source
    void replace
    (
        const label direction,
        const deviceSurfaceField<cmptType>& sf
    );

    //- Return a component field of the field
    tmp<deviceSurfaceField<cmptType>> component(const label direction) const;

    // Copies data in memory pool from OpenFOAM geometric surface field
    void copyIn(const GeometricField<T, fvsPatchField, surfaceMesh>& fld);

    // Copies data in memory pool from array
    void copyIn(const T* const fld);

    // Copies data from memory pool to OpenFOAM geometric surface field
    void copyOut(GeometricField<T, fvsPatchField, surfaceMesh>& fld);

    // Copies data from memory pool to array
    void copyOut(T* const fld);

    //- Store the old-time field
    void storeOldTimes() const;

    //- Store the old-time field
    void storeOldTime() const;

    //- Correct boundary field
    void correctBoundaryConditions();

    //- Return non-const old time field
    const deviceSurfaceField<T>& oldTime() const;

    deviceSurfaceField<T>& oldTime();

    // Reset to zero the field and the boundary patches
    void reset();

    // Member Operators

        //- Negate the field inplace. See notes in Field
        void negate();

        //- Copies data from one field to another already initialized
        void operator=(const deviceSurfaceField<T>& sf);

        // Sum the input field to the internal field.
        void operator+=(const deviceSurfaceField<T>& sf);

        // Subtract the input field from the internal field.
        void operator-=(const deviceSurfaceField<T>& sf);

        // Multiply the input field to the internal field.
        void operator*=(const deviceSurfaceScalarField& sf);

        // Multiply the input value to the internal field.
        void operator*=(const scalar& sf);

        // Divide the input field by the internal field.
        void operator/=(const deviceSurfaceScalarField& sf);
};

template <typename T>
tmp<deviceSurfaceField<T>> operator+
(
    const deviceSurfaceField<T>&,
    const deviceSurfaceField<T>&
);

template <typename T>
tmp<deviceSurfaceField<T>> operator+
(
    const deviceSurfaceField<T>&,
    const tmp<deviceSurfaceField<T>>&
);

template <typename T>
tmp<deviceSurfaceField<T>> operator+
(
    const tmp<deviceSurfaceField<T>>&,
    const tmp<deviceSurfaceField<T>>&
);

template <typename T>
tmp<deviceSurfaceField<T>> operator-
(
    const deviceSurfaceField<T>&,
    const deviceSurfaceField<T>&
);

template <typename T>
tmp<deviceSurfaceField<T>> operator-
(
    const deviceSurfaceField<T>&,
    const tmp<deviceSurfaceField<T>>&
);

template <typename T>
tmp<deviceSurfaceField<T>> operator-
(
    const tmp<deviceSurfaceField<T>>&,
    const tmp<deviceSurfaceField<T>>&
);

template <typename T>
tmp<deviceSurfaceField<T>> operator*
(
    const deviceSurfaceField<T>&,
    const scalar&
);

template <typename T>
tmp<deviceSurfaceField<T>> operator*
(
    const tmp<deviceSurfaceField<T>>&,
    const scalar&
);


template <typename T>
tmp<deviceSurfaceField<T>> operator*
(
    const deviceSurfaceField<T>&,
    const deviceSurfaceScalarField&
);

template <typename T>
tmp<deviceSurfaceField<T>> operator*
(
    const deviceSurfaceField<T>&,
    const tmp<deviceSurfaceScalarField>&
);

template <typename T>
tmp<deviceSurfaceField<T>> operator*
(
    const tmp<deviceSurfaceField<T>>&,
    const tmp<deviceSurfaceScalarField>&
);

template <typename T>
tmp<deviceSurfaceField<T>> operator/
(
    const deviceSurfaceField<T>&,
    const deviceSurfaceScalarField&
);

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

} // End namespace Foam

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //
#endif

// ************************************************************************* //

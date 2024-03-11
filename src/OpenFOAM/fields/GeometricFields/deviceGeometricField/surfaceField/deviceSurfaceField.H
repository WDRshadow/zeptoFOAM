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
    deviceGeometricField.H
    deviceSurfaceField.H
    deviceSurfaceField.C
*/

#include "volMesh.H"
#include "GeometricBoundaryField.H"
#include "fvPatchField.H"
#include "GeometricField.H"
#include "surfaceFields.H"

#include "deviceGeometricField.H"
#include "deviceBoundaryField.H"

#ifndef device_Surface_Field_H
#define device_Surface_Field_H

namespace Foam
{

// Forward Declarations
template <template<class> class deviceField, typename T>
class deviceVolumeField;
template <template<class> class deviceField, typename T>
class deviceSurfaceField;

/*---------------------------------------------------------------------------*\
                        Class deviceSurfaceField Declaration
\*---------------------------------------------------------------------------*/

template <template<class> class deviceField, typename T>
class deviceSurfaceField:
    public deviceGeometricField<deviceField>
{

protected:

    // Pointer to mirror OpenFOAM field (if any)
    GeometricField<T, fvsPatchField, surfaceMesh>* surfaceField_;

    // Pointers to corresponding cpu data (if any)
    T* srcFaceData_;

    // Face data
    deviceField<T> internalField_;

    typedef deviceBoundaryField<deviceField, T,
        GeometricBoundaryField<T, fvsPatchField, surfaceMesh>> deviceSurfaceBoundaryField;

    // Boundary object
    deviceSurfaceBoundaryField boundaryField_;

    //- Pointer to old time field
    mutable deviceSurfaceField<deviceField, T>* field0Ptr_;

    //- Current time index.
    //  Used to trigger the storing of the old-time value
    mutable label timeIndex_;

public:

    //- Component type
    typedef typename pTraits<T>::cmptType cmptType;

    //- Constructors

    // Default constructor (providing geometric field)
    deviceSurfaceField
    (
        const word& fieldName,
        const deviceMesh<deviceField>& mesh,
        GeometricField<T, fvsPatchField, surfaceMesh>& surfaceField
    );

    // Default constructor (providing pointer to data)
    deviceSurfaceField
    (
        const word& fieldName,
        const deviceMesh<deviceField>& mesh,
        T* surfaceField
    );

    // Default constructor (initialized with no assigned values)
    deviceSurfaceField
    (
        const word& fieldName,
        const deviceMesh<deviceField>& mesh,
        const word patchFieldType = "calculated"
    );

    // Default constructor (initialized with a constant value)
    deviceSurfaceField
    (
        const word& fieldName,
        const deviceMesh<deviceField>& mesh,
        const T& value,
        const word patchFieldType = "calculated"
    );

    //- copy constructor
    deviceSurfaceField(const deviceSurfaceField<deviceField, T>& vf);

    //- copy constructor from a tmp object
    deviceSurfaceField(tmp<deviceSurfaceField<deviceField, T>> tvf);

    //- copy constructor from a tmp object
    deviceSurfaceField(const word name, tmp<deviceSurfaceField<deviceField, T>> tvf);

    //- Clone
    inline tmp<deviceSurfaceField<deviceField, T>> clone() const;

    //- Destructors

        // Default destructor (Memory deletion)
        ~deviceSurfaceField();

    //- Member functions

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
        const deviceSurfaceField<deviceField, cmptType>& sf
    );

    //- Return a component field of the field
    tmp<deviceSurfaceField<deviceField, cmptType>> component(const label direction) const;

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

    //- Correct boundary field
    void correctBoundaryConditions();

    //- Return non-const old time field
    const deviceSurfaceField<deviceField, T>& oldTime() const;

    // Reset to zero the field and the boundary patches
    void reset();

    // Member Operators

        //- Copies data from one field to another already initialized
        void operator=(const deviceSurfaceField<deviceField, T>& sf);

        // Sum the input field to the internal field.
        void operator+=(const deviceSurfaceField<deviceField, T>& sf);

        // Subtract the input field from the internal field.
        void operator-=(const deviceSurfaceField<deviceField, T>& sf);

        // Multiply the input field to the internal field.
        void operator*=(const deviceSurfaceField<deviceField, scalar>& sf);

        // Multiply the input value to the internal field.
        void operator*=(const scalar& sf);

        // Divide the input field by the internal field.
        void operator/=(const deviceSurfaceField<deviceField, scalar>& sf);
};

template <template<class> class deviceField, typename T>
tmp<deviceSurfaceField<deviceField, T>> operator+
(
    const deviceSurfaceField<deviceField, T>&,
    const deviceSurfaceField<deviceField, T>&
);

template <template<class> class deviceField, typename T>
tmp<deviceSurfaceField<deviceField, T>> operator+
(
    const deviceSurfaceField<deviceField, T>&,
    const tmp<deviceSurfaceField<deviceField, T>>&
);

template <template<class> class deviceField, typename T>
tmp<deviceSurfaceField<deviceField, T>> operator+
(
    const tmp<deviceSurfaceField<deviceField, T>>&,
    const tmp<deviceSurfaceField<deviceField, T>>&
);

template <template<class> class deviceField, typename T>
tmp<deviceSurfaceField<deviceField, T>> operator-
(
    const deviceSurfaceField<deviceField, T>&,
    const deviceSurfaceField<deviceField, T>&
);

template <template<class> class deviceField, typename T>
tmp<deviceSurfaceField<deviceField, T>> operator-
(
    const deviceSurfaceField<deviceField, T>&,
    const tmp<deviceSurfaceField<deviceField, T>>&
);

template <template<class> class deviceField, typename T>
tmp<deviceSurfaceField<deviceField, T>> operator*
(
    const deviceSurfaceField<deviceField, T>&,
    const scalar&
);

template <template<class> class deviceField, typename T>
tmp<deviceSurfaceField<deviceField, T>> operator*
(
    const deviceSurfaceField<deviceField, T>&,
    const deviceSurfaceField<deviceField, scalar>&
);

template <template<class> class deviceField, typename T>
tmp<deviceSurfaceField<deviceField, T>> operator*
(
    const deviceSurfaceField<deviceField, T>&,
    const tmp<deviceSurfaceField<deviceField, scalar>>&
);

template <template<class> class deviceField, typename T>
tmp<deviceSurfaceField<deviceField, T>> operator*
(
    const tmp<deviceSurfaceField<deviceField, T>>&,
    const tmp<deviceSurfaceField<deviceField, scalar>>&
);

template <template<class> class deviceField, typename T>
tmp<deviceSurfaceField<deviceField, T>> operator/
(
    const deviceSurfaceField<deviceField, T>&,
    const deviceSurfaceField<deviceField, scalar>&
);

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

} // End namespace Foam

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //
#endif

// ************************************************************************* //

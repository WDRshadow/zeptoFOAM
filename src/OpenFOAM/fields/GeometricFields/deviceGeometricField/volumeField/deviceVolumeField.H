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
    deviceVolumeField

Description
    Container for a field that is topologically on the volume cells.

SourceFiles
    deviceVolumeField.H
    deviceVolumeField.C
*/

#ifndef device_Volume_Field_H
#define device_Volume_Field_H

#include "volMesh.H"
#include "GeometricBoundaryField.H"
#include "fvPatchField.H"
#include "GeometricField.H"

#include "deviceGeometricField.H"
#include "deviceBoundaryField.H"

namespace Foam
{

// Forward Declarations
template <template<class> class deviceField, typename T>
class deviceVolumeField;
template <template<class> class deviceField, typename T>
class deviceSurfaceField;


/*---------------------------------------------------------------------------*\
                Class deviceVolumeField Declaration
\*---------------------------------------------------------------------------*/

template <template<class> class deviceField, typename T>
class deviceVolumeField:
    public deviceGeometricField<deviceField>
{

protected:

    // Pointer to mirror OpenFOAM field (if any)
    GeometricField<T, fvPatchField, volMesh>* volumeField_;

    // Pointers to corresponding cpu data (if any)
    T* srcCellData_;

    // Internal cell data
    deviceField<T> internalField_;

    typedef deviceBoundaryField<deviceField, T,
        GeometricBoundaryField<T, fvPatchField, volMesh>> deviceVolumeBoundaryField;

    // Boundary object
    deviceVolumeBoundaryField boundaryField_;

    //- Pointer to old time field
    mutable deviceVolumeField<deviceField, T>* field0Ptr_;

    //- Current time index.
    //  Used to trigger the storing of the old-time value
    mutable label timeIndex_;

public:

    //- Component type
    typedef typename pTraits<T>::cmptType cmptType;

    //- Constructors

    //- constructor providing geometric field
    deviceVolumeField
    (
        const word& fieldName,
        const deviceMesh<deviceField>& mesh,
        GeometricField<T, fvPatchField, volMesh>& volumeField
    );

    //- constructor providing pointer to data
    deviceVolumeField
    (
        const word& fieldName,
        const deviceMesh<deviceField>& mesh,
        T* volumeField
    );

    //- constructor initialized with no assigned values
    deviceVolumeField
    (
        const word& fieldName,
        const deviceMesh<deviceField>& mesh,
        const word patchFieldType = "calculated"
    );

    //- constructor initialized with a constant value
    deviceVolumeField
    (
        const word& fieldName,
        const deviceMesh<deviceField>& mesh,
        const T& value,
        const word patchFieldType = "calculated"
    );

    //- Clone
    inline tmp<deviceVolumeField<deviceField, T>> clone() const;

    //- copy constructor
    deviceVolumeField(const deviceVolumeField<deviceField, T>& vf);

    //- copy constructor from a tmp object
    deviceVolumeField(tmp<deviceVolumeField<deviceField, T>> tvf);

    //- copy constructor from a string and a tmp object
    deviceVolumeField(const word name, tmp<deviceVolumeField<deviceField, T>> tvf);

    //- Destructors

        //- Default destructor.
        ~deviceVolumeField();

    //- Member functions

    // This function returns a pointer to the mirror OpenFOAM field (if any)
    GeometricField<T, fvPatchField, volMesh>& volumeField()
    {
        return *volumeField_;
    }

    // This function returns a pointer to the mirror OpenFOAM field (if any)
    const GeometricField<T, fvPatchField, volMesh>& volumeField() const
    {
        return *volumeField_;
    }

    // This function returns a pointer to the corresponding cpu data (if any)
    T * srcCellData()
    {
        return srcCellData_;
    };

    // This function returns a pointer to the corresponding cpu data (if any)
    T const * srcCellData() const
    {
        return srcCellData_;
    };

    // This function returns a pointer to the array of the internal cell data
    const deviceField<T>& internalField() const
    {
        return internalField_;
    };

    // This function returns a pointer to the array of the internal cell data
    deviceField<T>& internalField()
    {
        return internalField_;
    };

    // This function returns a reference to the boundary object
    const deviceVolumeBoundaryField& boundaryField() const
    {
        return boundaryField_;
    };

    // This function returns a reference to the boundary object
    deviceVolumeBoundaryField& boundaryField()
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
    // with a provided deviceVolumeField
    void replace
    (
        const label direction,
        const deviceVolumeField<deviceField, cmptType>& vf
    );

    // Replace the internal field and boundary field
    // with a constant value
    void replace
    (
        const label direction,
        const scalar value
    );

    //- Return a component field of the field
    tmp<deviceVolumeField<deviceField, cmptType>> component(const label direction) const;

    // Copies data in memory pool from OpenFOAM geometric volume field
    void copyIn(const GeometricField<T, fvPatchField, volMesh>& fld);

    // Copies data in memory pool from array
    void copyIn(const T* const fld);

    // Copies data from memory pool to OpenFOAM geometric volume field
    void copyOut(GeometricField<T, fvPatchField, volMesh>& fld);

    // Copies data from memory pool to array
    void copyOut(T* const fld);

    //- Store the old-time field
    void storeOldTimes() const;

    //- Does the field need a reference level for solution
    bool needReference() const;

    //- Correct boundary field
    void correctBoundaryConditions();

    //- Return non-const old time field
    const deviceVolumeField<deviceField, T>& oldTime() const;

    // Set a reference value for the field. This routine works for scalar fields
    // or for vector field but the refValue is the same for all the components.
    void setRefValue( label refCell, scalar refValue );

    // Reset to zero the field and the boundary patches
    void reset();

    //- Compute the reciprocal of a deviceVolumeField
    deviceVolumeField<deviceField, T>& reciprocal();

    // Member Operators

        //- Copies data from one field to another already initialized
        void operator=(const deviceVolumeField<deviceField, T>& vf);

        //- Copies a constant value to the whole field
        // void operator=(Type& value);

        //- Unary operators

        // Sum the input field to the internal field.
        void operator+=(const deviceVolumeField<deviceField, T>& vf);

        // Subtract the input field from the internal field.
        void operator-=(const deviceVolumeField<deviceField, T>& vf);

        // Multiply the input field to the internal field.
        void operator*=(const deviceVolumeField<deviceField, scalar>& vf);

        // void operator+=(const cpuField<Type>& fld);
        // void operator+=(const tmp<cpuField<Type>>& fld);

        // void operator-=(const cpuField<Type>& fld);
        // void operator-=(const tmp<cpuField<Type>>& fld);

        // void operator*=(const cpuField<Type>& fld);
        // void operator*=(const tmp<cpuField<Type>>& fld);

        void operator/=(const deviceField<scalar>& fld);
        // void operator/=(const tmp<cpuField<scalar>>& fld);

        // void operator+=(const Type& value);
        // void operator-=(const Type& value);

        // void operator*=(const scalar& value);
        // void operator/=(const scalar& value);
};

template <template<class> class deviceField, typename T>
tmp<deviceVolumeField<deviceField, T>> operator-
(
    const tmp<deviceVolumeField<deviceField, T>>&
);

template <template<class> class deviceField, typename T>
tmp<deviceVolumeField<deviceField, T>> operator+
(
    const deviceVolumeField<deviceField, T>&,
    const deviceVolumeField<deviceField, T>&
);

template <template<class> class deviceField, typename T>
tmp<deviceVolumeField<deviceField, T>> operator+
(
    const deviceVolumeField<deviceField, T>&,
    const tmp<deviceVolumeField<deviceField, T>>&
);

template <template<class> class deviceField, typename T>
tmp<deviceVolumeField<deviceField, T>> operator+
(
    const tmp<deviceVolumeField<deviceField, T>>&,
    const tmp<deviceVolumeField<deviceField, T>>&
);

template <template<class> class deviceField, typename T>
tmp<deviceVolumeField<deviceField, T>> operator-
(
    const deviceVolumeField<deviceField, T>&,
    const deviceVolumeField<deviceField, T>&
);

template <template<class> class deviceField, typename T>
tmp<deviceVolumeField<deviceField, T>> operator-
(
    const deviceVolumeField<deviceField, T>&,
    const tmp<deviceVolumeField<deviceField, T>>&
);

template <template<class> class deviceField, typename T>
tmp<deviceVolumeField<deviceField, T>> operator*
(
    const deviceVolumeField<deviceField, T>&,
    const deviceVolumeField<deviceField, scalar>&
);

template <template<class> class deviceField, typename T>
tmp<deviceVolumeField<deviceField, T>> operator*
(
    const deviceVolumeField<deviceField, scalar>&,
    const tmp<deviceVolumeField<deviceField, T>>&
);

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

} // End namespace Foam

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

#endif

// ************************************************************************* //

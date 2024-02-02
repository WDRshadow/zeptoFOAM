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

    // Default constructor (providing geometric field)
    deviceVolumeField
    (
        const word& fieldName,
        const deviceMesh<deviceField>& mesh,
        GeometricField<T, fvPatchField, volMesh>& volumeField
    );

    // Default constructor (providing pointer to data)
    deviceVolumeField
    (
        const word& fieldName,
        const deviceMesh<deviceField>& mesh,
        T* volumeField
    );

    // Default constructor (initialized with no assigned values)
    deviceVolumeField
    (
        const word& fieldName,
        const deviceMesh<deviceField>& mesh,
        const word patchFieldType = "calculated"
    );

    // Default constructor (initialized with a constant value)
    deviceVolumeField
    (
        const word& fieldName,
        const deviceMesh<deviceField>& mesh,
        T& value,
        const word patchFieldType = "calculated"
    );

    // Default destructor.
    ~deviceVolumeField();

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
        Info << "(I) before time index" << nl;
        return timeIndex_;
        Info << "(I) after time index" << nl;
    };

    //- Write-access to the time index of the field
    inline label& timeIndex() noexcept
    {
        Info << "before time index" << nl;
        return timeIndex_;
        Info << "after time index" << nl;
    };

    // Return the number of components in the current field
    static label nComponents()
    {
        return sizeof(T)/sizeof(scalar);
    };

    // Replace the internal field and boundary field from an external source
    void replace
    (
        const label direction,
        const deviceVolumeField<deviceField, cmptType>& vf
    );

    //- Return a component field of the field
    tmp<deviceVolumeField<deviceField, cmptType>> component(const label direction) const;

    // Copies source data into memory pool (cell values)
    void cellValuesCopyIn( uint64 nElements = 0, uint64 offset = 0);

    // Copies source data into memory pool (boundary values)
    void bdryValuesCopyIn();

    // Copies memory pool data back into source (cell values)
    void cellValuesCopyOut(uint64 nElements = 0, uint64 offset = 0);

    // Copies memory pool data back into source (boundary values)
    void bdryValuesCopyOut();

    //- Store the old-time field
    void storeOldTimes() const;

    //- Correct boundary field
    void correctBoundaryConditions();

    //- Return non-const old time field
    const deviceVolumeField<deviceField, T>& oldTime() const;

    // Set a reference value for the field. This routine works for scalar fields
    // or for vector field but the refValue is the same for all the components.
    void setRefValue( label refCell, scalar refValue );

    // Reset to zero the field and the boundary patches
    void reset();

    // Initialize the internal field (target) with the gradient of the input (source) field.
    deviceVolumeField<deviceField, T>& initGrad( deviceVolumeField<deviceField, scalar>& arg ); // fldBnd_t* fbp );

    // Sum the input field to the internal field.
    deviceVolumeField<deviceField, T>& operator += ( deviceVolumeField<deviceField, T>& rhs );

    // Subtract the input field from the internal field.
    deviceVolumeField<deviceField, T>& operator -= ( deviceVolumeField<deviceField, T>& rhs );

    // Multiply the input field to the internal field.
    deviceVolumeField<deviceField, T>& operator *= ( deviceVolumeField<deviceField, T>& rhs );

    // Member Operators

        //- Copies data from one field to another already initialized
        // void operator=(const cpuField<Type>& fld);

        //- Copies a constant value to the whole field
        // void operator=(Type& value);

        //- Unary operators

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

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

} // End namespace Foam

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

#endif

// ************************************************************************* //

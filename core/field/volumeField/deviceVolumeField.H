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

#ifndef device_Mirror_Volume_Field_H
#define device_Mirror_Volume_Field_H

#include "deviceGeometricField.H"
#include "volFields.H"
#ifdef have_cuda
#include "cudaField.H"
#else
#include "cpuField.H"
#endif

namespace Foam
{

#ifdef have_cuda
template <class T> using deviceField = cudaField<T>;
#else
template <class T> using deviceField = cpuField<T>;
#endif

// Estimates the memory occupancy of the volume field arrays in bytes
template <typename T>
uint64 deviceVolumeFieldSize( fvMesh& mesh );

static word cellValues_n = "Cell Values";
static word bdryValues_n = "Boundary Values";

/*---------------------------------------------------------------------------*\
                Class deviceVolumeFieldSize Declaration
\*---------------------------------------------------------------------------*/

template <class MemPool, typename T>
class deviceVolumeField:
    public deviceGeometricField<MemPool>
{

protected:

    // Pointers to corresponding cpu data (if any)
    T* srcCellData_;
    // T* srcBdryData_;

    // Internal cell data
    deviceField<T> cellValues_;

    // Boundary face data
    deviceField<T> bdryValues_;

    // Number of components of the field
    label nComp_;

    // Internal and boundary cell data names
    word cellValuesName_;
    word bdryValuesName_;

    // Internal and boundary cell data array sizes
    label cellValuesSize_;
    label bdryValuesSize_;

public:

    // Default constructor (providing geometric field)
    deviceVolumeField
    (
        const word& fieldName,
        deviceMesh<MemPool>& mesh,
        GeometricField<T, fvPatchField, volMesh>& volumeField //,
        // fldBnd_t* fbp
    );

    // Default constructor (providing pointer to data)
    deviceVolumeField
    (
        const word& fieldName,
        deviceMesh<MemPool>& mesh,
        T* volumeField //,
        // fldBnd_t* fbp
    );

    // Default constructor (initialized with no assigned values)
    deviceVolumeField
    (
        const word& fieldName,
        deviceMesh<MemPool>& mesh //,
        // fldBnd_t* fbp
    );

    // Default constructor (initialized with a constant value)
    deviceVolumeField
    (
        const word& fieldName,
        deviceMesh<MemPool>& mesh,
        T& value
    );

    // Default destructor.
    ~deviceVolumeField();

    // This function returns a pointer to the corresponding cpu data (if any)
    T const * srcCellData() const { return srcCellData_; };

    // This function returns a pointer to the corresponding cpu data (if any)
    // T const * srcBdryData() const { return srcBdryData_; };

    // This function returns a pointer to the array of the internal cell data
    const deviceField<T> cellValues() const { return cellValues_; };

    // This function returns a pointer to the array of the boundary cell data
    const deviceField<T> bdryValues() const { return bdryValues_; };

    // This function returns the internal cell data array name
    const word& cellValuesName() const { return cellValuesName_; };

    // This function returns the boundary cell data array name
    const word& bdryValuesName() const { return bdryValuesName_; };

    // This function returns the internal cell data array sizes
    const label& cellValuesSize() const { return cellValuesSize_; };

    // This function returns the boundary cell data array sizes
    const label& bdryValuesSize() const { return bdryValuesSize_; };

    // Copies source data into memory pool (cell values)
    void cellValuesCopyIn( uint64 nElements = 0, uint64 offset = 0);

    // Copies source data into memory pool (boundary values)
    void bdryValuesCopyIn( uint64 nElements = 0, uint64 offset = 0);

    // Copies memory pool data back into source (cell values)
    void cellValuesCopyOut(uint64 nElements = 0, uint64 offset = 0);

    // Copies memory pool data back into source (boundary values)
    void bdryValuesCopyOut(uint64 nElements = 0, uint64 offset = 0);

    // Set a reference value for the field. This routine works for scalar fields or for vector field but the refValue is the same for all the components.
    void setRefValue( label refCell, scalar refValue );

    // Function used to update the pointer to the definition of the boundary condition to be applied to the field and then apply them.
    void UpdateBoundaryValues( void ); // fldBnd_t* fbp );

    // Reset to zero the field and the boundary patches
    void reset();

    // Initialize the internal field (target) with the gradient of the input (source) field.
    deviceVolumeField<MemPool, T>& initGrad( deviceVolumeField<MemPool, scalar>& arg ); // fldBnd_t* fbp );

    // Sum the input field to the internal field.
    deviceVolumeField<MemPool, T>& operator += ( deviceVolumeField<MemPool, T>& rhs );

    // Subtract the input field from the internal field.
    deviceVolumeField<MemPool, T>& operator -= ( deviceVolumeField<MemPool, T>& rhs );

    // Multiply the input field to the internal field.
    deviceVolumeField<MemPool, T>& operator *= ( deviceVolumeField<MemPool, T>& rhs );

};

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

} // End namespace Foam

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

#endif

// ************************************************************************* //

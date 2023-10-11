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

#include "deviceGeometricField.H"
#include "deviceVolumeField.H"
#include "surfaceFields.H"
#ifdef have_cuda
#include "cudaField.H"
#else
#include "cpuField.H"
#endif

namespace Foam
{

#ifndef device_Mirror_Surface_Field_H
#define device_Mirror_Surface_Field_H

#ifdef have_cuda
template <class T> using deviceField = cudaField<T>;
#else
template <class T> using deviceField = cpuField<T>;
#endif

// Estimates the memory occupancy of the volume field arrays in bytes
template <typename T>
uint64 deviceSurfaceFieldSize( fvMesh& mesh );

static word faceValues_n = "Face Values";

/*---------------------------------------------------------------------------*\
                        Class deviceSurfaceField Declaration
\*---------------------------------------------------------------------------*/

template <class MemPool, typename T>
class deviceSurfaceField:
    public deviceGeometricField<MemPool>
{

protected:

    // Pointers to corresponding cpu data (if any)
    T* srcFaceData_;
    // T* srcBdryData_;

    // Face data
    deviceField<T> faceValues_;

    // Boundary face data
    deviceField<T> bdryValues_;

    // Number of components of the field
    label nComp_;

    // Internal and boundary cell data names
    word faceValuesName_;
    word bdryValuesName_;

    // Size of the field (in bytes)
    label faceValuesSize_;
    label bdryValuesSize_;

public:

    // Default constructor (providing geometric field)
    deviceSurfaceField
    (
        const word& fieldName,
        deviceMesh<MemPool>& mesh,
        GeometricField<T, fvsPatchField, surfaceMesh>& surfaceField //,
    // fldBnd_t* fbp
    );

    // Default constructor (providing pointer to data)
    deviceSurfaceField
    (
        const word& fieldName,
        deviceMesh<MemPool>& mesh,
        T* surfaceField //,
    // fldBnd_t* fbp
    );

    // Default constructor (initialized with no assigned values)
    deviceSurfaceField
    (
        const word& fieldName,
        deviceMesh<MemPool>& mesh //,
    // fldBnd_t* fbp
    );

    // Default destructor (Memory deletion)
    ~deviceSurfaceField();

    // This function returns a pointer to the corresponding cpu data (if any)
    T const * srcFaceData() const { return srcFaceData_; };

    // This function returns a pointer to the corresponding cpu data (if any)
    // T const * srcBdryData() const { return srcBdryData_; };

    // Get the pointer to the internal face values at current time step
    const deviceField<T> faceValues() const { return faceValues_; };

    // This function returns a pointer to the array of the boundary face data
    const deviceField<T> bdryValues() const { return bdryValues_; };

    // This function returns the face data array name
    const word& faceValuesName() const { return faceValuesName_; };

    // This function returns the boundary face data array name
    const word& bdryValuesName() const { return bdryValuesName_; };

    // This function returns the face data array sizes
    const label& faceValuesSize() const { return faceValuesSize_; };

    // This function returns the boundary face data array sizes
    const label& bdryValuesSize() const { return bdryValuesSize_; };

    // Copies source data into memory pool (face values)
    void faceValuesCopyIn( uint64 nElements = 0, uint64 offset = 0);

    // Copies source data into memory pool (boundary values)
    void bdryValuesCopyIn( uint64 nElements = 0, uint64 offset = 0);

    // Copies memory pool data back into source (face values)
    void faceValuesCopyOut(uint64 nElements = 0, uint64 offset = 0);

    // Copies memory pool data back into source (boundary values)
    void bdryValuesCopyOut(uint64 nElements = 0, uint64 offset = 0);

    // Return the number of components in the current field
    label nComponents() const { return nComp_; };

    // Reset to zero the field and the boundary patches
    void reset();

    // Interpolate on the faces a field that is defined on the cells (single field)
    void flux( deviceVolumeField<MemPool, T>& fld );

    // Interpolate on the faces a field that is defined on the cells (two fields)
    void dFlux
    (
        deviceVolumeField<MemPool, T>& fld01,
        deviceVolumeField<MemPool, T>& fld02
    );

};

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

} // End namespace Foam

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //
#endif

// ************************************************************************* //
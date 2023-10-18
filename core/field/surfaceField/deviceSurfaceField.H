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
#include "deviceBoundaryField.H"
#include "deviceVolumeField.H"
#include "surfaceFields.H"

#ifndef device_Mirror_Surface_Field_H
#define device_Mirror_Surface_Field_H

namespace Foam
{

#define deviceSurfaceBoundaryField deviceBoundaryField<deviceField, T, GeometricBoundaryField<T, fvsPatchField, surfaceMesh>>

// Estimates the memory occupancy of the volume field arrays in bytes
template <typename T>
uint64 deviceSurfaceFieldSize( fvMesh& mesh );

static word faceValues_n = "Face Values";

/*---------------------------------------------------------------------------*\
                        Class deviceSurfaceField Declaration
\*---------------------------------------------------------------------------*/

template <template<class> class deviceField, typename T>
class deviceSurfaceField:
    public deviceGeometricField<deviceField>
{

protected:

    // Pointers to corresponding cpu data (if any)
    T* srcFaceData_;

    // Face data
    deviceField<T> faceValues_;

    // Boundary object
    deviceSurfaceBoundaryField boundaryField_;

    // Number of components of the field
    label nComp_;

    // Internal and boundary cell data names
    word faceValuesName_;

    // Size of the field (in bytes)
    label faceValuesSize_;

public:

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
        const deviceMesh<deviceField>& mesh
    );

    // Default constructor (initialized with a constant value)
    deviceSurfaceField
    (
        const word& fieldName,
        const deviceMesh<deviceField>& mesh,
        T& value
    );

    // Default destructor (Memory deletion)
    ~deviceSurfaceField();

    // This function returns a pointer to the corresponding cpu data (if any)
    T const * srcFaceData() const { return srcFaceData_; };

    // Get the pointer to the internal face values at current time step
    const deviceField<T> faceValues() const { return faceValues_; };

    // This function returns a reference to the boundary object
    const deviceSurfaceBoundaryField& boundaryField() const { return boundaryField_; };

    // This function returns the face data array name
    const word& faceValuesName() const { return faceValuesName_; };

    // This function returns the face data array sizes
    const label& faceValuesSize() const { return faceValuesSize_; };

    // Copies source data into memory pool (face values)
    void faceValuesCopyIn( uint64 nElements = 0, uint64 offset = 0);

    // Copies source data into memory pool (boundary values)
    void bdryValuesCopyIn();

    // Copies memory pool data back into source (face values)
    void faceValuesCopyOut(uint64 nElements = 0, uint64 offset = 0);

    // Copies memory pool data back into source (boundary values)
    void bdryValuesCopyOut();

    // Return the number of components in the current field
    label nComponents() const { return nComp_; };

    // Reset to zero the field and the boundary patches
    void reset();

    // Interpolate a volume field on the faces
    void interpolate(const deviceVolumeField<deviceField, T>& vol);

    // Interpolate on the faces a field that is defined on the cells (single field)
    // void flux( deviceVolumeField<deviceField, T>& fld );

    // Interpolate on the faces a field that is defined on the cells (two fields)
    // void dFlux
    // (
    //    deviceVolumeField<deviceField, T>& fld01,
    //     deviceVolumeField<deviceField, T>& fld02
    // );

};

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

} // End namespace Foam

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //
#endif

// ************************************************************************* //
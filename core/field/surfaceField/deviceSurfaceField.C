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

\*---------------------------------------------------------------------------*/

#include "deviceSurfaceField.H"
// #ifdef have_cuda
// #include "cudaField.H"
// #endif
// #include "cpuField.H"

// * * * * * * * * * * * * * * * Constructors  * * * * * * * * * * * * * * * //

// Default constructor (providing geometric field)
template <template<class> class deviceField, typename T>
Foam::deviceSurfaceField<deviceField, T>::deviceSurfaceField
(
    const word& fieldName,
    deviceMesh<deviceField>& mesh,
    GeometricField<T, fvsPatchField, surfaceMesh>& surfaceField //,
    // fldBnd_t* fbp
):
    Foam::deviceGeometricField<deviceField>::deviceGeometricField( fieldName, mesh ), // fldBnd_t* fbp );
    srcFaceData_((T*) surfaceField.data()),
    // srcBdryData_((T*) surfaceField.[???]),
    faceValues_(fieldName & "_" & faceValues_n, mesh.nInternalFaces(), (T*) surfaceField.data()),
    bdryValues_(), // bdryValues_(this->fieldName() & "_" & bdryValues_n, mesh.nBoundaryFaces(), (T*) surfaceField.[???]),
    faceValuesSize_(mesh.nInternalFaces()),
    bdryValuesSize_(mesh.nBoundaryFaces()),
    faceValuesName_(fieldName & "_" & faceValues_n),
    bdryValuesName_(fieldName & "_" & bdryValues_n)
{};

// Default constructor (providing pointer to data)
template <template<class> class deviceField, typename T>
Foam::deviceSurfaceField<deviceField, T>::deviceSurfaceField
(
    const word& fieldName,
    deviceMesh<deviceField>& mesh,
    T* surfaceField //,
    // fldBnd_t* fbp
):
    Foam::deviceGeometricField<deviceField>::deviceGeometricField( fieldName, mesh ), // fldBnd_t* fbp );
    srcFaceData_((T*) surfaceField),
    // srcBdryData_((T*) ???),
    faceValues_(fieldName & "_" & faceValues_n, mesh.nInternalFaces(), (T*) surfaceField),
    bdryValues_(), // bdryValues_(this->fieldName() & "_" & bdryValues_n, mesh.nBoundaryFaces(), (T*) ???),
    faceValuesSize_(mesh.nInternalFaces()),
    bdryValuesSize_(mesh.nBoundaryFaces()),
    faceValuesName_(fieldName & "_" & faceValues_n),
    bdryValuesName_(fieldName & "_" & bdryValues_n)
{};

// Default constructor (initialized with no assigned values)
template <template<class> class deviceField, typename T>
Foam::deviceSurfaceField<deviceField, T>::deviceSurfaceField
(
    const word& fieldName,
    deviceMesh<deviceField>& mesh //,
    // fldBnd_t* fbp
):
    Foam::deviceGeometricField<deviceField>::deviceGeometricField( fieldName, mesh ), // fldBnd_t* fbp );
    srcFaceData_(nullptr),
    // srcBdryData_(nullptr),
    faceValues_(fieldName & "_" & faceValues_n, mesh.nInternalFaces()),
    bdryValues_(), // bdryValues_(this->fieldName() & "_" & bdryValues_n, mesh.nBoundaryFaces()),
    faceValuesSize_(mesh.nInternalFaces()),
    bdryValuesSize_(mesh.nBoundaryFaces()),
    faceValuesName_(fieldName & "_" & faceValues_n),
    bdryValuesName_(fieldName & "_" & bdryValues_n)
{};

// Default destructor (Memory deletion)
template <template<class> class deviceField, typename T>
Foam::deviceSurfaceField<deviceField, T>::~deviceSurfaceField()
{

}

// * * * * * * * * * * * * * Public Member Functions  * * * * * * * * * * * //

// Copies source data into memory pool (face values)
template <template<class> class deviceField, typename T>
void Foam::deviceSurfaceField<deviceField, T>::faceValuesCopyIn( uint64 nElements, uint64 offset)
{
    if (this->srcFaceData_ != nullptr)
        faceValues_.copyIn(nElements, offset);
    else Info << "ERROR: no source data pointer for \"" << this->faceValuesName_ << "\" volume field." << nl;
    return;
};

// Copies source data into memory pool (boundary values)
template <template<class> class deviceField, typename T>
void Foam::deviceSurfaceField<deviceField, T>::bdryValuesCopyIn( uint64 nElements, uint64 offset)
{
    // if (this->srcBdryData_ != nullptr)
    //     bdryValues_.copyIn(nElements, offset);
    // else Info << "ERROR: no source data pointer for \"" << this->bdryValuesName_ << "\" volume field." << nl;
    return;
};

// Copies memory pool data back into source (face values)
template <template<class> class deviceField, typename T>
void Foam::deviceSurfaceField<deviceField, T>::faceValuesCopyOut(uint64 nElements, uint64 offset)
{
    if (this->srcFaceData_ != nullptr)
        faceValues_.copyOut(nElements, offset);
    else Info << "ERROR: no source data pointer for \"" << this->faceValuesName_ << "\" volume field." << nl;
    return;
};

// Copies memory pool data back into source (boundary values)
template <template<class> class deviceField, typename T>
void Foam::deviceSurfaceField<deviceField, T>::bdryValuesCopyOut(uint64 nElements, uint64 offset)
{
    // if (this->srcBdryData_ != nullptr)
    //     bdryValues_.copyOut(nElements, offset);
    // else Info << "ERROR: no source data pointer for \"" << this->bdryValuesName_ << "\" volume field." << nl;
    return;
};

// Reset to zero the field and the boundary patches
template <template<class> class deviceField, typename T>
void Foam::deviceSurfaceField<deviceField, T>::reset()
{
    /*
    // Local variables
    const label& face_lo    = 0
    const label& face_hi    = this->mesh_.nInternalFaces()-1;
    const label& bdry_lo    = this->mesh_.nInternalFaces();
    const label& bdry_hi    = this->mesh_.nFaces()-1;
    const label& nComp      = nComp_;
    const label& nFaces     = this->mesh_.nFaces();
                T* faceValues = this->faceValues();
    // Computation
    m_kernels[cpu_KERNELS]->SrfFldInternalFaceSetToZero
    (
    face_lo,    // Start index for the cell values
    face_hi,    // End index for the cell values
    nComp,      // Number of components in the field
    nFaces, // Cell stride used to save the cell data
    faceValues  // Cell values of the field
    );
    m_kernels[cpu_KERNELS]->SrfFldBoundaryFaceSetToZero
    (
    face_lo,    // Start index for the cell values
    face_hi,    // End index for the cell values
    nComp,      // Number of components in the field
    nFaces, // Cell stride used to save the cell data
    faceValues  // Cell values of the field
    );
    */
    return;
};

// Interpolate on the faces a field that is defined on the cells (single field)
template <template<class> class deviceField, typename T>
void Foam::deviceSurfaceField<deviceField, T>::flux( deviceVolumeField<deviceField, T>& fld )
{
    /*
    // Local variables
    const label& face_lo        = 0
    const label& face_hi        = this->mesh_.nInternalFaces()-1;
    const label& bdry_lo        = this->mesh_.nInternalFaces();
    const label& bdry_hi        = this->mesh_.nFaces()-1;
    const label& nComp          = fld.nComponents();
    const label& nInternalFaces = this->mesh_.nInternalFaces();
    const label& cellStride     = this->mesh_.cellStride();
    const label& nFaces     = this->mesh_.nFaces();
    const label& bdryStride     = this->mesh_.bdryStride();
    const label* owners         = this->mesh_.ownersId();
    const label* neighs         = this->mesh_.neighsId();
    const grd_k* FareaVec       = this->mesh_.FareaVec();
    const grd_k* cfInterp       = this->mesh_.interp();
    const     T* cellValues     = fld.cellValues();
    const     T* devCellValues  = fld.devCellValues();
    const     T* bdryValues     = fld.bdryValues();
    const     T* devBdryValues  = fld.devBdryValues();
                T* fluxFld        = this->faceValues();
    // Interpolate a field that is defined on the cell to the faces using
    // Interpolation coefficients stored in the mesh object
    m_kernels[cpu_KERNELS]->SrfFldInterpolateCellValuesOnInternalFaces
    (
    face_lo,        // Start index for the faces loop
    face_hi,        // End index for the faces loop
    nComp,          // Number of components of the field to be interpolated
    nInternalFaces, // Number of internal faces
    cellStride,     // Cell stride
    nFaces,     // Faces stride
    owners,         // Vector of the owners of the faces
    neighs,         // Vector of the neighbours of the faces
    cellValues,     // Cell values of the field to be interpolated
    cfInterp,       // Interpolation coefficients
    FareaVec,       // Face area vector of the faces
    fluxFld         // Vector of the interpolated values on the faces
    );
    // Interpolate flux on boundary faces
    m_kernels[cpu_KERNELS]->SrfFldInterpolateCellValuesOnBdryFaces
    (
    bdry_lo,        // Start index for the faces loop
    bdry_hi,        // End index for the faces loop
    nComp,          // Number of components of the field to be interpolated
    nInternalFaces, // Number of internal faces
    bdryStride,     // Cell stride
    nFaces,     // Faces stride
    bdryValues,     // Boundary values for the field
    FareaVec,       // Faces area vector on the boundaries
    fluxFld         // Vector of the interpolated values on the faces
    );
    */
    return;
};

// Interpolate on the faces a field that is defined on the cells (two fields)
template <template<class> class deviceField, typename T>
void Foam::deviceSurfaceField<deviceField, T>::dFlux
(
    deviceVolumeField<deviceField, T>& fld01,
    deviceVolumeField<deviceField, T>& fld02
)
{
    /*
    // Local variables
    const label& face_lo        = 0
    const label& face_hi        = this->mesh_.nInternalFaces()-1;
    const label& bdry_lo        = this->mesh_.nInternalFaces();
    const label& bdry_hi        = this->mesh_.nFaces()-1;
    const label& nComp          = fld01.nComponents();
    const label& nInternalFaces = this->mesh_.nInternalFaces();
    const label& cellStride     = this->mesh_.cellStride();
    const label& nFaces         = this->mesh_.nFaces();
    const label& bdryStride     = this->mesh_.bdryStride();
    const label* owners         = this->mesh_.ownersId();
    const label* neighs         = this->mesh_.neighsId();
    const grd_k* FareaVec       = this->mesh_.FareaVec();
    const grd_k* cfInterp       = this->mesh_.interp();
    const T*     cellValues01   = fld01.cellValues();
    const T*     bdryValues01   = fld01.bdryValues();
    const T*     cellValues02   = fld02.cellValues();
    const T*     bdryValues02   = fld02.bdryValues();
            T*     fluxFld        = this->faceValues();
    // Interpolate a field that is defined on the cell to the faces using interpolation coefficients stored in the mesh object
    m_kernels[cpu_KERNELS]->SrfFldInterpolateCellValuesOnInternalFaces2Flds
    (
    face_lo,        // Start index for the faces loop
    face_hi,        // End index for the faces loop
    nComp,          // Number of components of the field to be interpolated
    nInternalFaces, // Number of internal faces
    cellStride,     // Cell stride
    nFaces,     // Faces stride
    owners,         // Vector of the owners of the faces
    neighs,         // Vector of the neighbours of the faces
    cellValues01,   // Cell values of the field to be interpolated
    cellValues02,   // Cell values of the field to be interpolated
    cfInterp,       // Interpolation coefficients
    FareaVec,       // Face area vector of the faces
    fluxFld         // Vector of the interpolated values on the faces
    );
    // Interpolate flux on boundary faces
    m_kernels[cpu_KERNELS]->SrfFldInterpolateCellValuesOnBdryFaces2Flds
    (
    bdry_lo,        // Start index for the faces loop
    bdry_hi,        // End index for the faces loop
    nComp,          // Number of components of the field to be interpolated
    nInternalFaces, // Number of internal faces
    bdryStride,     // Cell stride
    nFaces,     // Faces stride
    bdryValues01,   // Boundary values for the field
    bdryValues02,   // Boundary values for the field
    FareaVec,       // Faces area vector on the boundaries
    fluxFld         // Vector of the interpolated values on the faces
    );
    */
    return;
};

// * * * * * * * * * * * * * Private Member Functions  * * * * * * * * * * * //

// * * * * * * * * * * * * * Non-member functions  * * * * * * * * * * * //

// Estimates the memory occupancy of the volume field arrays in bytes
template <typename T>
uint64 Foam::deviceSurfaceFieldSize( fvMesh& mesh )
{
    uint64 bytesOccupancy = 0;

    // faceValues_ memory occupancy
    bytesOccupancy += mesh.nFaces()*sizeof(T);

    // bdryValues_ memory occupancy
    // bytesOccupancy += mesh.nBoundaryFaces()*sizeof(T);

    return bytesOccupancy;
}

// * * * * * * * * * * * * * Explicit instantiations  * * * * * * * * * * * //

// template class Foam::deviceSurfaceField<Foam::cpuMemoryPool, Foam::label>;
// template class Foam::deviceSurfaceField<Foam::cpuMemoryPool, Foam::scalar>;
// template class Foam::deviceSurfaceField<Foam::cpuMemoryPool, Foam::vector>;

// #ifdef have_cuda
// template class Foam::deviceSurfaceField<Foam::cudaMemoryPool, Foam::label>;
// template class Foam::deviceSurfaceField<Foam::cudaMemoryPool, Foam::scalar>;
// template class Foam::deviceSurfaceField<Foam::cudaMemoryPool, Foam::vector>;
// #endif

template class Foam::deviceSurfaceField<Foam::deviceField, Foam::label>;
template class Foam::deviceSurfaceField<Foam::deviceField, Foam::scalar>;
template class Foam::deviceSurfaceField<Foam::deviceField, Foam::vector>;

template uint64 Foam::deviceSurfaceFieldSize<Foam::label> ( fvMesh& mesh );
template uint64 Foam::deviceSurfaceFieldSize<Foam::scalar>( fvMesh& mesh );
template uint64 Foam::deviceSurfaceFieldSize<Foam::vector>( fvMesh& mesh );

// ************************************************************************* //

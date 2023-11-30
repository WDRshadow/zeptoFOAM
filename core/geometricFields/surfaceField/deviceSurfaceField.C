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
#include "deviceVolumeField.H"

// * * * * * * * * * * * * * * * Constructors  * * * * * * * * * * * * * * * //

// Default constructor (providing geometric field)
template <template<class> class deviceField, typename T>
Foam::deviceSurfaceField<deviceField, T>::deviceSurfaceField
(
    const word& fieldName,
    const deviceMesh<deviceField>& mesh,
    GeometricField<T, fvsPatchField, surfaceMesh>& surfaceField
):
    Foam::deviceGeometricField<deviceField>::deviceGeometricField(fieldName, mesh),
    surfaceField_(&surfaceField),
    srcFaceData_((T*) surfaceField.data()),
    internalField_(mesh.nInternalFaces(), (T*) surfaceField.data()),
    boundaryField_(fieldName, mesh.boundaryMesh(), surfaceField.boundaryFieldRef(false)),
    field0Ptr_(nullptr)
{};

// Default constructor (providing pointer to data)
template <template<class> class deviceField, typename T>
Foam::deviceSurfaceField<deviceField, T>::deviceSurfaceField
(
    const word& fieldName,
    const deviceMesh<deviceField>& mesh,
    T* surfaceField
):
    Foam::deviceGeometricField<deviceField>::deviceGeometricField(fieldName, mesh),
    surfaceField_(nullptr),
    srcFaceData_((T*) surfaceField),
    internalField_(mesh.nInternalFaces(), (T*) surfaceField),
    boundaryField_(fieldName, mesh.boundaryMesh()),
    field0Ptr_(nullptr)
{};

// Default constructor (initialized with no assigned values)
template <template<class> class deviceField, typename T>
Foam::deviceSurfaceField<deviceField, T>::deviceSurfaceField
(
    const word& fieldName,
    const deviceMesh<deviceField>& mesh
):
    Foam::deviceGeometricField<deviceField>::deviceGeometricField(fieldName, mesh),
    surfaceField_(nullptr),
    srcFaceData_(nullptr),
    internalField_(mesh.nInternalFaces()),
    boundaryField_(fieldName, mesh.boundaryMesh()),
    field0Ptr_(nullptr)
{};

// constructor (initialized with a constant value)
template <template<class> class deviceField, typename T>
Foam::deviceSurfaceField<deviceField, T>::deviceSurfaceField
(
    const word& fieldName,
    const deviceMesh<deviceField>& mesh,
    T& value
):
    Foam::deviceGeometricField<deviceField>::deviceGeometricField(fieldName, mesh),
    surfaceField_(nullptr),
    srcFaceData_(nullptr),
    internalField_(mesh.nInternalFaces(), value),
    boundaryField_(fieldName, mesh.boundaryMesh(), value),
    field0Ptr_(nullptr)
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
        internalField_.copyIn(nElements, offset);
    else Info << "ERROR: no source data pointer for \"" << this->name_ << "\" volume field." << nl;
    return;
};

// Copies source data into memory pool (boundary values)
template <template<class> class deviceField, typename T>
void Foam::deviceSurfaceField<deviceField, T>::bdryValuesCopyIn()
{
    boundaryField_.copyIn();
    return;
};

// Copies memory pool data back into source (face values)
template <template<class> class deviceField, typename T>
void Foam::deviceSurfaceField<deviceField, T>::faceValuesCopyOut(uint64 nElements, uint64 offset)
{
    if (this->srcFaceData_ != nullptr)
        internalField_.copyOut(nElements, offset);
    else Info << "ERROR: no source data pointer for \"" << this->name_ << "\" volume field." << nl;
    return;
};

// Copies memory pool data back into source (boundary values)
template <template<class> class deviceField, typename T>
void Foam::deviceSurfaceField<deviceField, T>::bdryValuesCopyOut()
{
    boundaryField_.copyOut();
    return;
};

//- Return non-const old time field
template <template<class> class deviceField, typename T>
const Foam::deviceSurfaceField<deviceField, T>& Foam::deviceSurfaceField<deviceField, T>::oldTime() const
{
    if (!field0Ptr_)
    {
        Info << "Old time storage not implemented yet!" << endl;
        /*field0Ptr_ = new deviceSurfaceField<deviceField, T>
        (
            this->name_ + "_0",
            this->mesh_,
            this->volumeField_->oldTime()
        );*/
    }
    else
    {
        Info << "Old time storage not implemented yet!" << endl;
        // storeOldTimes();
    }

    return *field0Ptr_;
}

// Reset to zero the field and the boundary patches
template <template<class> class deviceField, typename T>
void Foam::deviceSurfaceField<deviceField, T>::reset()
{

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

    // Boundary values memory occupancy
    bytesOccupancy += mesh.nBoundaryFaces()*sizeof(T);

    return bytesOccupancy;
}

// * * * * * * * * * * * * * Explicit instantiations  * * * * * * * * * * * //

template class Foam::deviceSurfaceField<Foam::cpuField, Foam::label>;
template class Foam::deviceSurfaceField<Foam::cpuField, Foam::scalar>;
template class Foam::deviceSurfaceField<Foam::cpuField, Foam::vector>;

#ifdef have_cuda
template class Foam::deviceSurfaceField<Foam::cudaField, Foam::label>;
template class Foam::deviceSurfaceField<Foam::cudaField, Foam::scalar>;
template class Foam::deviceSurfaceField<Foam::cudaField, Foam::vector>;
#endif

template uint64 Foam::deviceSurfaceFieldSize<Foam::label> ( fvMesh& mesh );
template uint64 Foam::deviceSurfaceFieldSize<Foam::scalar>( fvMesh& mesh );
template uint64 Foam::deviceSurfaceFieldSize<Foam::vector>( fvMesh& mesh );

// ************************************************************************* //

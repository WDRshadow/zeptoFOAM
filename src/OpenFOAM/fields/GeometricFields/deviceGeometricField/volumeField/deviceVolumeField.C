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

#include "deviceVolumeField.H"
#include "deviceSurfaceField.H"

// * * * * * * * * * * * * * * * Constructors  * * * * * * * * * * * * * * * //

// Default constructor (providing geometric field)
template <template<class> class deviceField, typename T>
Foam::deviceVolumeField<deviceField, T>::deviceVolumeField
(
    const word& fieldName,
    const deviceMesh<deviceField>& mesh,
    GeometricField<T, fvPatchField, volMesh>& volumeField
):
    Foam::deviceGeometricField<deviceField>::deviceGeometricField(fieldName, mesh),
    volumeField_(&volumeField),
    srcCellData_(reinterpret_cast<T*>(volumeField.data())),
    internalField_(mesh.nCells(), reinterpret_cast<T*>(volumeField.data())),
    boundaryField_(internalField_, mesh, volumeField.boundaryFieldRef(false)),
    field0Ptr_(nullptr),
    timeIndex_(volumeField.timeIndex())
{
}

// Default constructor (providing pointer to data)
template <template<class> class deviceField, typename T>
Foam::deviceVolumeField<deviceField, T>::deviceVolumeField
(
    const word& fieldName,
    const deviceMesh<deviceField>& mesh,
    T* volumeField
):
    Foam::deviceGeometricField<deviceField>::deviceGeometricField(fieldName, mesh),
    volumeField_(nullptr),
    srcCellData_(volumeField),
    internalField_(mesh.nCells(), volumeField),
    boundaryField_(internalField_, mesh),
    field0Ptr_(nullptr),
    timeIndex_(0) // WIP: should store the current time index of the simulation
{
}

// Default constructor (initialized with no assigned values)
template <template<class> class deviceField, typename T>
Foam::deviceVolumeField<deviceField, T>::deviceVolumeField
(
    const word& fieldName,
    const deviceMesh<deviceField>& mesh,
    const word patchFieldType
):
    Foam::deviceGeometricField<deviceField>::deviceGeometricField(fieldName, mesh),
    volumeField_(nullptr),
    srcCellData_(nullptr),
    internalField_(mesh.nCells(), Zero),
    boundaryField_(internalField_, mesh, Zero, patchFieldType),
    field0Ptr_(nullptr),
    timeIndex_(0) // WIP: should store the current time index of the simulation
{
}

// constructor (initialized with a constant value)
template <template<class> class deviceField, typename T>
Foam::deviceVolumeField<deviceField, T>::deviceVolumeField
(
    const word& fieldName,
    const deviceMesh<deviceField>& mesh,
    const T& value,
    const word patchFieldType
):
    Foam::deviceGeometricField<deviceField>::deviceGeometricField(fieldName, mesh),
    volumeField_(nullptr),
    srcCellData_(nullptr),
    internalField_(mesh.nCells(), value),
    boundaryField_(internalField_, mesh, value, patchFieldType),
    field0Ptr_(nullptr),
    timeIndex_(0) // WIP: should store the current time index of the simulation
{
}

template <template<class> class deviceField, typename T>
Foam::deviceVolumeField<deviceField, T>::deviceVolumeField
(
    const deviceVolumeField<deviceField, T>& vf
):
    Foam::deviceGeometricField<deviceField>::deviceGeometricField(vf.name(), vf.mesh()),
    volumeField_(nullptr),
    srcCellData_(nullptr),
    internalField_(vf.internalField()),
    boundaryField_(vf.boundaryField()),
    field0Ptr_(nullptr),
    timeIndex_(vf.timeIndex())
{
}

template <template<class> class deviceField, typename T>
Foam::deviceVolumeField<deviceField, T>::deviceVolumeField
(
    tmp<deviceVolumeField<deviceField, T>> tvf
):
    Foam::deviceGeometricField<deviceField>::deviceGeometricField(tvf.ref().name(), tvf.ref().mesh()),
    volumeField_(nullptr),
    srcCellData_(nullptr),
    internalField_(tvf.ref().internalField()),
    boundaryField_(tvf.ref().boundaryField()),
    field0Ptr_(nullptr),
    timeIndex_(tvf.ref().timeIndex())
{
}

template <template<class> class deviceField, typename T>
Foam::deviceVolumeField<deviceField, T>::deviceVolumeField
(
    const word name,
    tmp<deviceVolumeField<deviceField, T>> vf
):
    Foam::deviceGeometricField<deviceField>::deviceGeometricField(name, vf.ref().mesh()),
    volumeField_(nullptr),
    srcCellData_(nullptr),
    internalField_(vf.ref().internalField()),
    boundaryField_(vf.ref().boundaryField()),
    field0Ptr_(nullptr),
    timeIndex_(vf.ref().timeIndex())
{
}

// * * * * * * * * * * * * * Destructor  * * * * * * * * * * * //

// Destructor of the class (clear memory)
template <template<class> class deviceField, typename T>
Foam::deviceVolumeField<deviceField, T>::~deviceVolumeField()
{
    if (field0Ptr_)
        delete field0Ptr_;
}

// * * * * * * * * * * * * * Public Member Functions  * * * * * * * * * * * //

template <template<class> class deviceField, typename T>
bool Foam::deviceVolumeField<deviceField, T>::needReference() const
{
    // Search all boundary conditions, if any are
    // fixed-value or mixed (Robin) do not set reference level for solution.

    bool needRef = true;

    label numPatches = this->boundaryField_.numPatches();
    for (label patchi=0; patchi<numPatches; ++patchi)
    {
        if (this->boundaryField_[patchi].fixesValue())
        {
            needRef = false;
            break;
        }
    }

    return returnReduceAnd(needRef);
}

template <template<class> class deviceField, typename T>
void Foam::deviceVolumeField<deviceField, T>::replace
(
    const label direction,
    const deviceVolumeField<deviceField, cmptType>& vf
)
{
    label numPatches = this->boundaryField_.numPatches();
    this->internalField_.replace(direction, vf.internalField());
    for (label patchi=0; patchi<numPatches; ++patchi)
    {
        this->boundaryField_[patchi].replace
        (
            direction,
            vf.boundaryField()[patchi]
        );
    }
}

template <template<class> class deviceField, typename T>
void Foam::deviceVolumeField<deviceField, T>::replace
(
    const label direction,
    const scalar value
)
{
    label numPatches = this->boundaryField_.numPatches();
    this->internalField_.replace(direction, value);
    for (label patchi=0; patchi<numPatches; ++patchi)
    {
        this->boundaryField_[patchi].replace
        (
            direction,
            value
        );
    }
}

template <template<class> class deviceField, typename T>
Foam::tmp<Foam::deviceVolumeField<deviceField, typename Foam::deviceVolumeField<deviceField, T>::cmptType>>
Foam::deviceVolumeField<deviceField, T>::component(const label direction) const
{
    tmp<deviceVolumeField<deviceField, cmptType>> tvf
    (
        new deviceVolumeField<deviceField, cmptType>
        (
            "vf-component",
            this->mesh()
        )
    );

    deviceVolumeField<deviceField, cmptType>& vf = tvf.ref();
    vf.internalField() = this->internalField_.component(direction);

    return tvf;
}

// Copies data in memory pool from OpenFOAM geometric volume field
template <template<class> class deviceField, typename T>
void Foam::deviceVolumeField<deviceField, T>::copyIn
(
    const GeometricField<T, fvPatchField, volMesh>& fld
)
{
    this->internalField_.copyIn(fld.cdata());
    this->boundaryField_.copyIn(fld.boundaryField());
    return;
}

// Copies data in memory pool from array
template <template<class> class deviceField, typename T>
void Foam::deviceVolumeField<deviceField, T>::copyIn(const T* const fld)
{
    this->internalField_.copyIn(fld);
    this->boundaryField_.copyIn(fld+this->mesh_.nCells());
    return;
}

// Copies data from memory pool to OpenFOAM geometric volume field
template <template<class> class deviceField, typename T>
void Foam::deviceVolumeField<deviceField, T>::copyOut
(
    GeometricField<T, fvPatchField, volMesh>& fld
)
{
    this->internalField_.copyOut(fld.data());
    this->boundaryField_.copyOut(fld.boundaryFieldRef(false));
    return;
}

// Copies data from memory pool to array
template <template<class> class deviceField, typename T>
void Foam::deviceVolumeField<deviceField, T>::copyOut(T* const fld)
{
    this->internalField_.copyOut(fld);
    this->boundaryField_.copyOut(fld+this->mesh_.nCells());
    return;
}

//- Store the old-time field
template <template<class> class deviceField, typename T>
void Foam::deviceVolumeField<deviceField, T>::storeOldTimes() const
{
    if (field0Ptr_)
    {
        if (field0Ptr_->timeIndex_ < this->timeIndex_)
        {
            field0Ptr_->internalField_ = this->internalField_;
            label numPatches = this->mesh_.boundaryMesh().size();
            for (label patchi = 0; patchi < numPatches; ++patchi)
            {
                field0Ptr_->boundaryField_[patchi] = this->boundaryField_[patchi];
            }
            field0Ptr_->timeIndex_ = this->timeIndex_;
        }
    }
    return;
}

//- Return non-const old time field
template <template<class> class deviceField, typename T>
const Foam::deviceVolumeField<deviceField, T>& Foam::deviceVolumeField<deviceField, T>::oldTime() const
{
    if (!field0Ptr_)
    {
        if (volumeField_)
        {
            field0Ptr_ = new deviceVolumeField<deviceField, T>
            (
                this->name_ + "_0",
                this->mesh_,
                this->volumeField_->oldTime()
            );
        }
        else
        {
            field0Ptr_ = new deviceVolumeField<deviceField, T>
            (
                this->name_ + "_0",
                this->mesh_
            );
        }
    }
    else
    {
        storeOldTimes();
    }

    this->timeIndex_ = this->volumeField_->time().timeIndex();

    return *field0Ptr_;
}

template <template<class> class deviceField, typename T>
void Foam::deviceVolumeField<deviceField, T>::correctBoundaryConditions()
{
    // this->setUpToDate();
    storeOldTimes();
    boundaryField_.evaluate();
}

// Set a reference value for the field. This routine works for scalar fields or for vector field but the refValue is the same for all the components.
template <template<class> class deviceField, typename T>
void Foam::deviceVolumeField<deviceField, T>::setRefValue( label refCell, scalar refValue )
{
    NotImplemented;
    return;
}

// Reset to zero the field and the boundary patches
template <template<class> class deviceField, typename T>
void Foam::deviceVolumeField<deviceField, T>::reset()
{
    NotImplemented;
    return;
}

template <template<class> class deviceField, typename T>
Foam::deviceVolumeField<deviceField, T>&
Foam::deviceVolumeField<deviceField, T>::reciprocal()
{
    this->internalField().reciprocal();
    const label numPatches = this->boundaryField_.numPatches();
    for (label patchi=0; patchi<numPatches; ++patchi)
    {
        this->boundaryField()[patchi].reciprocal();
    }

    return *this;
}

// * * * * * * * * * * * * * * * Member Operators  * * * * * * * * * * * * * //

template <template<class> class deviceField, typename T>
inline Foam::tmp<Foam::deviceVolumeField<deviceField, T>> Foam::deviceVolumeField<deviceField, T>::clone() const
{
    tmp<Foam::deviceVolumeField<deviceField, T>> fld
    (
        new Foam::deviceVolumeField<deviceField, T>(*this)
    );
    return fld;
}

template <template<class> class deviceField, typename T>
void Foam::deviceVolumeField<deviceField, T>::operator=
(
    const Foam::deviceVolumeField<deviceField, T>& vf
)
{
    this->internalField_ = vf.internalField();
    label numPatches = this->boundaryField_.numPatches();
    for (label patchi=0; patchi<numPatches; ++patchi)
    {
        this->boundaryField_[patchi] = vf.boundaryField()[patchi];
    }
}

template <template<class> class deviceField, typename T>
void Foam::deviceVolumeField<deviceField, T>::operator+=
(
    const Foam::deviceVolumeField<deviceField, T>& vf
)
{
    this->internalField_ += vf.internalField();
    label numPatches = this->boundaryField_.numPatches();
    for (label patchi=0; patchi<numPatches; ++patchi)
    {
        this->boundaryField_[patchi] += vf.boundaryField()[patchi];
    }
}

template <template<class> class deviceField, typename T>
void Foam::deviceVolumeField<deviceField, T>::operator-=
(
    const Foam::deviceVolumeField<deviceField, T>& vf
)
{
    this->internalField_ -= vf.internalField();
    label numPatches = this->boundaryField_.numPatches();
    for (label patchi=0; patchi<numPatches; ++patchi)
    {
        this->boundaryField_[patchi] -= vf.boundaryField()[patchi];
    }
}

template <template<class> class deviceField, typename T>
void Foam::deviceVolumeField<deviceField, T>::operator*=
(
    const Foam::deviceVolumeField<deviceField, scalar>& vf
)
{
    this->internalField_ *= vf.internalField();
    label numPatches = this->boundaryField_.numPatches();
    for (label patchi=0; patchi<numPatches; ++patchi)
    {
        this->boundaryField_[patchi] *= vf.boundaryField()[patchi];
    }
}

template <template<class> class deviceField, typename T>
void Foam::deviceVolumeField<deviceField, T>::operator/=(const deviceField<scalar>& fld)
{
    this->internalField_ /= fld;
}

// * * * * * * * * * * * * * * * Global Operators  * * * * * * * * * * * * * //

template <template<class> class deviceField, typename T>
Foam::tmp<Foam::deviceVolumeField<deviceField, T>> Foam::operator-
(
    const tmp<deviceVolumeField<deviceField, T>>& tA
)
{
    tmp<deviceVolumeField<deviceField, T>> tC(tA.ptr());

    tC.ref().internalField().negate();
    label numPatches = tC.ref().boundaryField().numPatches();
    for (label patchi=0; patchi<numPatches; ++patchi)
    {
        tC.ref().boundaryField()[patchi].negate();
    }

    return tC;
}

template <template<class> class deviceField, typename T>
Foam::tmp<Foam::deviceVolumeField<deviceField, T>> Foam::operator+
(
    const deviceVolumeField<deviceField, T>& tA,
    const deviceVolumeField<deviceField, T>& tB
)
{
    tmp<deviceVolumeField<deviceField, T>> tC = tA.clone();
    tC.ref() += tB;
    return tC;
}

template <template<class> class deviceField, typename T>
Foam::tmp<Foam::deviceVolumeField<deviceField, T>> Foam::operator+
(
    const deviceVolumeField<deviceField, T>& tA,
    const tmp<deviceVolumeField<deviceField, T>>& tB
)
{
    tmp<deviceVolumeField<deviceField, T>> tC = tA.clone();
    tC.ref() += tB.ref();
    return tC;
}

template <template<class> class deviceField, typename T>
Foam::tmp<Foam::deviceVolumeField<deviceField, T>> Foam::operator-
(
    const deviceVolumeField<deviceField, T>& tA,
    const deviceVolumeField<deviceField, T>& tB
)
{
    tmp<deviceVolumeField<deviceField, T>> tC = tA.clone();
    tC.ref() -= tB;
    return tC;
}

template <template<class> class deviceField, typename T>
Foam::tmp<Foam::deviceVolumeField<deviceField, T>> Foam::operator-
(
    const deviceVolumeField<deviceField, T>& tA,
    const tmp<deviceVolumeField<deviceField, T>>& tB
)
{
    tmp<deviceVolumeField<deviceField, T>> tC = tA.clone();
    tC.ref() -= tB.ref();
    return tC;
}

template <template<class> class deviceField, typename T>
Foam::tmp<Foam::deviceVolumeField<deviceField, T>> Foam::operator*
(
    const deviceVolumeField<deviceField, T>& tA,
    const deviceVolumeField<deviceField, scalar>& tB
)
{
    tmp<deviceVolumeField<deviceField, T>> tC = tA.clone();
    tC.ref() *= tB;
    return tC;
}

template <template<class> class deviceField, typename T>
Foam::tmp<Foam::deviceVolumeField<deviceField, T>> Foam::operator*
(
    const deviceVolumeField<deviceField, scalar>& tA,
    const tmp<deviceVolumeField<deviceField, T>>& tB
)
{
    tmp<deviceVolumeField<deviceField, T>> tC = tB.ref().clone();
    tC.ref() *= tA;
    return tC;
}

// * * * * * * * * * * * * * Private Member Functions  * * * * * * * * * * * //

// * * * * * * * * * * * * * Non-member functions  * * * * * * * * * * * //

// * * * * * * * * * * * * * Explicit instantiations  * * * * * * * * * * * //

#define maketmpVolumeFieldUnaryGlobalOperator(deviceField, TypeA, Op)                          \
    template Foam::tmp<Foam::deviceVolumeField<deviceField, Foam::TypeA>> Foam::operator Op (  \
        const tmp<Foam::deviceVolumeField<deviceField, Foam::TypeA>>& tA                       \
    );

#define makeVolumeFieldGlobalOperator(deviceField, TypeA, TypeB, Op)                           \
    template Foam::tmp<Foam::deviceVolumeField<deviceField, Foam::TypeA>> Foam::operator Op (  \
        const Foam::deviceVolumeField<deviceField, Foam::TypeA>& tA,                           \
        const Foam::deviceVolumeField<deviceField, Foam::TypeB>& tB                            \
    );

#define maketmpVolumeFieldGlobalOperator(deviceField, TypeA, TypeB, Op)                        \
    template Foam::tmp<Foam::deviceVolumeField<deviceField, Foam::TypeB>> Foam::operator Op (  \
        const Foam::deviceVolumeField<deviceField, Foam::TypeA>& tA,                           \
        const tmp<Foam::deviceVolumeField<deviceField, Foam::TypeB>>& tB                       \
    );

#ifdef have_cuda
template class Foam::deviceVolumeField<Foam::cudaField, Foam::scalar>;
template class Foam::deviceVolumeField<Foam::cudaField, Foam::vector>;
template class Foam::deviceVolumeField<Foam::cudaField, Foam::tensor>;

maketmpVolumeFieldUnaryGlobalOperator(Foam::cudaField, scalar, -)
maketmpVolumeFieldUnaryGlobalOperator(Foam::cudaField, vector, -)
maketmpVolumeFieldUnaryGlobalOperator(Foam::cudaField, tensor, -)

makeVolumeFieldGlobalOperator(Foam::cudaField, scalar, scalar, +)
makeVolumeFieldGlobalOperator(Foam::cudaField, vector, vector, +)
makeVolumeFieldGlobalOperator(Foam::cudaField, tensor, tensor, +)
makeVolumeFieldGlobalOperator(Foam::cudaField, scalar, scalar, -)
makeVolumeFieldGlobalOperator(Foam::cudaField, vector, vector, -)
makeVolumeFieldGlobalOperator(Foam::cudaField, tensor, tensor, -)
makeVolumeFieldGlobalOperator(Foam::cudaField, scalar, scalar, *)
makeVolumeFieldGlobalOperator(Foam::cudaField, vector, scalar, *)
makeVolumeFieldGlobalOperator(Foam::cudaField, tensor, scalar, *)

maketmpVolumeFieldGlobalOperator(Foam::cudaField, scalar, scalar, +)
maketmpVolumeFieldGlobalOperator(Foam::cudaField, vector, vector, +)
maketmpVolumeFieldGlobalOperator(Foam::cudaField, tensor, tensor, +)
maketmpVolumeFieldGlobalOperator(Foam::cudaField, scalar, scalar, -)
maketmpVolumeFieldGlobalOperator(Foam::cudaField, vector, vector, -)
maketmpVolumeFieldGlobalOperator(Foam::cudaField, tensor, tensor, -)
maketmpVolumeFieldGlobalOperator(Foam::cudaField, scalar, scalar, *)
maketmpVolumeFieldGlobalOperator(Foam::cudaField, scalar, vector, *)
maketmpVolumeFieldGlobalOperator(Foam::cudaField, scalar, tensor, *)
#else
template class Foam::deviceVolumeField<Foam::cpuField, Foam::scalar>;
template class Foam::deviceVolumeField<Foam::cpuField, Foam::vector>;
template class Foam::deviceVolumeField<Foam::cpuField, Foam::tensor>;

maketmpVolumeFieldUnaryGlobalOperator(Foam::cpuField, scalar, -)
maketmpVolumeFieldUnaryGlobalOperator(Foam::cpuField, vector, -)
maketmpVolumeFieldUnaryGlobalOperator(Foam::cpuField, tensor, -)

makeVolumeFieldGlobalOperator(Foam::cpuField, scalar, scalar, +)
makeVolumeFieldGlobalOperator(Foam::cpuField, vector, vector, +)
makeVolumeFieldGlobalOperator(Foam::cpuField, tensor, tensor, +)
makeVolumeFieldGlobalOperator(Foam::cpuField, scalar, scalar, -)
makeVolumeFieldGlobalOperator(Foam::cpuField, vector, vector, -)
makeVolumeFieldGlobalOperator(Foam::cpuField, tensor, tensor, -)
makeVolumeFieldGlobalOperator(Foam::cpuField, scalar, scalar, *)
makeVolumeFieldGlobalOperator(Foam::cpuField, vector, scalar, *)
makeVolumeFieldGlobalOperator(Foam::cpuField, tensor, scalar, *)

maketmpVolumeFieldGlobalOperator(Foam::cpuField, scalar, scalar, +)
maketmpVolumeFieldGlobalOperator(Foam::cpuField, vector, vector, +)
maketmpVolumeFieldGlobalOperator(Foam::cpuField, tensor, tensor, +)
maketmpVolumeFieldGlobalOperator(Foam::cpuField, scalar, scalar, -)
maketmpVolumeFieldGlobalOperator(Foam::cpuField, vector, vector, -)
maketmpVolumeFieldGlobalOperator(Foam::cpuField, tensor, tensor, -)
maketmpVolumeFieldGlobalOperator(Foam::cpuField, scalar, scalar, *)
maketmpVolumeFieldGlobalOperator(Foam::cpuField, scalar, vector, *)
maketmpVolumeFieldGlobalOperator(Foam::cpuField, scalar, tensor, *)
#endif

// ************************************************************************* //

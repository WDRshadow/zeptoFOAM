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
    srcFaceData_(reinterpret_cast<T*>(surfaceField.data())),
    internalField_(mesh.nInternalFaces(), reinterpret_cast<T*>(surfaceField.data())),
    boundaryField_(internalField_, mesh, surfaceField.boundaryFieldRef(false)),
    field0Ptr_(nullptr),
    timeIndex_(surfaceField.timeIndex())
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
    srcFaceData_(reinterpret_cast<T*>(surfaceField)),
    internalField_(mesh.nInternalFaces(), reinterpret_cast<T*>(surfaceField)),
    boundaryField_(internalField_, mesh),
    field0Ptr_(nullptr),
    timeIndex_(mesh.openFoamMesh().time().timeIndex())
{};

// Default constructor (initialized with no assigned values)
template <template<class> class deviceField, typename T>
Foam::deviceSurfaceField<deviceField, T>::deviceSurfaceField
(
    const word& fieldName,
    const deviceMesh<deviceField>& mesh,
    const word patchFieldType
):
    Foam::deviceGeometricField<deviceField>::deviceGeometricField(fieldName, mesh),
    surfaceField_(nullptr),
    srcFaceData_(nullptr),
    internalField_(mesh.nInternalFaces(), Zero),
    boundaryField_(internalField_, mesh, Zero, patchFieldType),
    field0Ptr_(nullptr),
    timeIndex_(mesh.openFoamMesh().time().timeIndex())
{};

// constructor (initialized with a constant value)
template <template<class> class deviceField, typename T>
Foam::deviceSurfaceField<deviceField, T>::deviceSurfaceField
(
    const word& fieldName,
    const deviceMesh<deviceField>& mesh,
    const T& value,
    const word patchFieldType
):
    Foam::deviceGeometricField<deviceField>::deviceGeometricField(fieldName, mesh),
    surfaceField_(nullptr),
    srcFaceData_(nullptr),
    internalField_(mesh.nInternalFaces(), value),
    boundaryField_(internalField_, mesh, value, patchFieldType),
    field0Ptr_(nullptr),
    timeIndex_(mesh.openFoamMesh().time().timeIndex())
{};

template <template<class> class deviceField, typename T>
Foam::deviceSurfaceField<deviceField, T>::deviceSurfaceField
(
    const deviceSurfaceField<deviceField, T>& sf
):
    Foam::deviceGeometricField<deviceField>::deviceGeometricField(sf.name(), sf.mesh()),
    surfaceField_(nullptr),
    srcFaceData_(nullptr),
    internalField_(sf.internalField()),
    boundaryField_(internalField_, sf.boundaryField()),
    field0Ptr_(nullptr),
    timeIndex_(sf.timeIndex())
{
}

template <template<class> class deviceField, typename T>
Foam::deviceSurfaceField<deviceField, T>::deviceSurfaceField
(
    tmp<deviceSurfaceField<deviceField, T>> svf
):
    Foam::deviceGeometricField<deviceField>::deviceGeometricField(svf.ref().name(), svf.ref().mesh()),
    surfaceField_(nullptr),
    srcFaceData_(nullptr),
    internalField_(svf.ref().internalField()),
    boundaryField_(internalField_, svf.ref().boundaryField()),
    field0Ptr_(nullptr),
    timeIndex_(svf.ref().timeIndex())
{
}

template <template<class> class deviceField, typename T>
Foam::deviceSurfaceField<deviceField, T>::deviceSurfaceField
(
    const word name,
    tmp<deviceSurfaceField<deviceField, T>> svf
):
    Foam::deviceGeometricField<deviceField>::deviceGeometricField(name, svf.ref().mesh()),
    surfaceField_(nullptr),
    srcFaceData_(nullptr),
    internalField_(svf.ref().internalField()),
    boundaryField_(internalField_, svf.ref().boundaryField()),
    field0Ptr_(nullptr),
    timeIndex_(svf.ref().timeIndex())
{
}


// * * * * * * * * * * * * * Destructors  * * * * * * * * * * * //

template <template<class> class deviceField, typename T>
Foam::deviceSurfaceField<deviceField, T>::~deviceSurfaceField()
{
}

// * * * * * * * * * * * * * Public Member Functions  * * * * * * * * * * * //

template <template<class> class deviceField, typename T>
inline Foam::tmp<Foam::deviceSurfaceField<deviceField, T>> Foam::deviceSurfaceField<deviceField, T>::clone() const
{
    tmp<Foam::deviceSurfaceField<deviceField, T>> fld
    (
        new Foam::deviceSurfaceField<deviceField, T>(*this)
    );
    return fld;
}

template <template<class> class deviceField, typename T>
void Foam::deviceSurfaceField<deviceField, T>::replace
(
    const label direction,
    const deviceSurfaceField<deviceField, cmptType>& sf
)
{
    label numPatches = this->boundaryField_.numPatches();
    this->internalField_.replace(direction, sf.internalField());
    for (label patchi=0; patchi<numPatches; ++patchi)
    {
        this->boundaryField_[patchi].replace
        (
            direction,
            sf.boundaryField()[patchi]
        );
    }
}

template <template<class> class deviceField, typename T>
Foam::tmp<Foam::deviceSurfaceField<deviceField, typename Foam::deviceSurfaceField<deviceField, T>::cmptType>>
Foam::deviceSurfaceField<deviceField, T>::component(const label direction) const
{
    tmp<deviceSurfaceField<deviceField, cmptType>> tsf
    (
        new deviceSurfaceField<deviceField, cmptType>
        (
            "sf-component",
            this->mesh()
        )
    );

    deviceSurfaceField<deviceField, cmptType>& sf = tsf.ref();
    sf.internalField() = this->internalField_.component(direction);
    for (label patchi = 0; patchi < this->boundaryField_.numPatches(); ++patchi)
    {
        sf.boundaryField()[patchi] = this->boundaryField_[patchi].component(direction);
    }

    return tsf;
}

// Copies data in memory pool from OpenFOAM geometric surface field
template <template<class> class deviceField, typename T>
void Foam::deviceSurfaceField<deviceField, T>::copyIn(const GeometricField<T, fvsPatchField, surfaceMesh>& fld)
{
    this->internalField_.copyIn(fld.cdata());
    this->boundaryField_.copyIn(fld.boundaryField());
    return;
}

// Copies data in memory pool from array
template <template<class> class deviceField, typename T>
void Foam::deviceSurfaceField<deviceField, T>::copyIn(const T* const fld)
{
    this->internalField_.copyIn(fld);
    this->boundaryField_.copyIn(fld+this->mesh_.nInternalFaces());
    return;
}

// Copies data from memory pool to OpenFOAM geometric surface field
template <template<class> class deviceField, typename T>
void Foam::deviceSurfaceField<deviceField, T>::copyOut(GeometricField<T, fvsPatchField, surfaceMesh>& fld)
{
    this->internalField_.copyOut(fld.data());
    this->boundaryField_.copyOut(fld.boundaryFieldRef(false));
    return;
}

// Copies data from memory pool to array
template <template<class> class deviceField, typename T>
void Foam::deviceSurfaceField<deviceField, T>::copyOut(T* const fld)
{
    this->internalField_.copyOut(fld);
    this->boundaryField_.copyOut(fld+this->mesh_.nInternalFaces());
    return;
}

//- Store the old-time field
template <template<class> class deviceField, typename T>
void Foam::deviceSurfaceField<deviceField, T>::storeOldTimes() const
{
    if
    (
        field0Ptr_
        && this->timeIndex_ != this->mesh().openFoamMesh().time().timeIndex()
        && !this->name().ends_with("_0")
    )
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
        this->timeIndex_ = this->mesh().openFoamMesh().time().timeIndex();
    }
}

//- Return non-const old time field
template <template<class> class deviceField, typename T>
const Foam::deviceSurfaceField<deviceField, T>& Foam::deviceSurfaceField<deviceField, T>::oldTime() const
{
    if (!field0Ptr_)
    {
        if (surfaceField_)
        {
            field0Ptr_ = new deviceSurfaceField<deviceField, T>
            (
                this->name_ + "_0",
                this->mesh_,
                this->surfaceField_->oldTime()
            );
        }
        else
        {
            field0Ptr_ = new deviceSurfaceField<deviceField, T>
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

    return *field0Ptr_;
}

template <template<class> class deviceField, typename T>
void Foam::deviceSurfaceField<deviceField, T>::correctBoundaryConditions()
{
    // this->setUpToDate();
    storeOldTimes();
    boundaryField_.evaluate();
}


// Reset to zero the field and the boundary patches
template <template<class> class deviceField, typename T>
void Foam::deviceSurfaceField<deviceField, T>::reset()
{
    NotImplemented;
    return;
};

// * * * * * * * * * * * * * Member operators  * * * * * * * * * * * //

template <template<class> class deviceField, typename T>
void Foam::deviceSurfaceField<deviceField, T>::operator=
(
    const Foam::deviceSurfaceField<deviceField, T>& sf
)
{
    this->internalField_ = sf.internalField();
    label numPatches = this->boundaryField_.numPatches();
    for (label patchi=0; patchi<numPatches; ++patchi)
    {
        this->boundaryField_[patchi] = sf.boundaryField()[patchi];
    }
}

// Sum the input field to the internal field
template <template<class> class deviceField, typename T>
void Foam::deviceSurfaceField<deviceField, T>::operator+=
(
    const Foam::deviceSurfaceField<deviceField, T>& sf
)
{
    this->internalField_ += sf.internalField();
    label numPatches = this->boundaryField_.numPatches();
    for (label patchi=0; patchi<numPatches; ++patchi)
    {
        this->boundaryField_[patchi] += sf.boundaryField()[patchi];
    }
}

template <template<class> class deviceField, typename T>
void Foam::deviceSurfaceField<deviceField, T>::operator-=
(
    const Foam::deviceSurfaceField<deviceField, T>& sf
)
{
    this->internalField_ -= sf.internalField();
    label numPatches = this->boundaryField_.numPatches();
    for (label patchi=0; patchi<numPatches; ++patchi)
    {
        this->boundaryField_[patchi] -= sf.boundaryField()[patchi];
    }
}

template <template<class> class deviceField, typename T>
void Foam::deviceSurfaceField<deviceField, T>::operator*=
(
    const Foam::deviceSurfaceField<deviceField, scalar>& sf
)
{
    this->internalField_ *= sf.internalField();
    label numPatches = this->boundaryField_.numPatches();
    for (label patchi=0; patchi<numPatches; ++patchi)
    {
        this->boundaryField_[patchi] *= sf.boundaryField()[patchi];
    }
}

template <template<class> class deviceField, typename T>
void Foam::deviceSurfaceField<deviceField, T>::operator*=
(
    const scalar& sf
)
{
    this->internalField_ *= sf;
    label numPatches = this->boundaryField_.numPatches();
    for (label patchi=0; patchi<numPatches; ++patchi)
    {
        this->boundaryField_[patchi] *= sf;
    }
}

template <template<class> class deviceField, typename T>
void Foam::deviceSurfaceField<deviceField, T>::operator/=
(
    const Foam::deviceSurfaceField<deviceField, scalar>& sf
)
{
    this->internalField_ /= sf.internalField();
    label numPatches = this->boundaryField_.numPatches();
    for (label patchi=0; patchi<numPatches; ++patchi)
    {
        this->boundaryField_[patchi] /= sf.boundaryField()[patchi];
    }
}


// * * * * * * * * * * * * * Private Member Functions  * * * * * * * * * * * //

// * * * * * * * * * * * * * Non-member functions  * * * * * * * * * * * //

// * * * * * * * * * * * * * * * Global Operators  * * * * * * * * * * * * * //

template <template<class> class deviceField, typename T>
Foam::tmp<Foam::deviceSurfaceField<deviceField, T>> Foam::operator+
(
    const deviceSurfaceField<deviceField, T>& tA,
    const deviceSurfaceField<deviceField, T>& tB
)
{
    tmp<deviceSurfaceField<deviceField, T>> tC(tA.clone());
    tC.ref() += tB;
    return tC;
}

template <template<class> class deviceField, typename T>
Foam::tmp<Foam::deviceSurfaceField<deviceField, T>> Foam::operator+
(
    const deviceSurfaceField<deviceField, T>& tA,
    const tmp<deviceSurfaceField<deviceField, T>>& tB
)
{
    tmp<deviceSurfaceField<deviceField, T>> tC(tA.clone());
    tC.ref() += tB.ref();
    return tC;
}

template <template<class> class deviceField, typename T>
Foam::tmp<Foam::deviceSurfaceField<deviceField, T>> Foam::operator+
(
    const tmp<deviceSurfaceField<deviceField, T>>& tA,
    const tmp<deviceSurfaceField<deviceField, T>>& tB
)
{
    tmp<deviceSurfaceField<deviceField, T>> tC(tA.ref().clone());
    tC.ref() += tB.ref();
    return tC;
}

template <template<class> class deviceField, typename T>
Foam::tmp<Foam::deviceSurfaceField<deviceField, T>> Foam::operator-
(
    const deviceSurfaceField<deviceField, T>& tA,
    const deviceSurfaceField<deviceField, T>& tB
)
{
    tmp<deviceSurfaceField<deviceField, T>> tC(tA.clone());
    tC.ref() -= tB;
    return tC;
}

template <template<class> class deviceField, typename T>
Foam::tmp<Foam::deviceSurfaceField<deviceField, T>> Foam::operator-
(
    const deviceSurfaceField<deviceField, T>& tA,
    const tmp<deviceSurfaceField<deviceField, T>>& tB
)
{
    tmp<deviceSurfaceField<deviceField, T>> tC(tA.clone());
    tC.ref() -= tB.ref();
    return tC;
}

template <template<class> class deviceField, typename T>
Foam::tmp<Foam::deviceSurfaceField<deviceField, T>> Foam::operator*
(
    const deviceSurfaceField<deviceField, T>& tA,
    const scalar& tB
)
{
    tmp<deviceSurfaceField<deviceField, T>> tC(tA.clone());
    tC.ref() *= tB;
    return tC;
}

template <template<class> class deviceField, typename T>
Foam::tmp<Foam::deviceSurfaceField<deviceField, T>> Foam::operator*
(
    const deviceSurfaceField<deviceField, T>& tA,
    const deviceSurfaceField<deviceField, scalar>& tB
)
{
    tmp<deviceSurfaceField<deviceField, T>> tC(tA.clone());
    tC.ref() *= tB;
    return tC;
}

template <template<class> class deviceField, typename T>
Foam::tmp<Foam::deviceSurfaceField<deviceField, T>> Foam::operator*
(
    const deviceSurfaceField<deviceField, T>& tA,
    const tmp<deviceSurfaceField<deviceField, scalar>>& tB
)
{
    tmp<deviceSurfaceField<deviceField, T>> tC(tA.clone());
    tC.ref() *= tB.ref();
    return tC;
}

template <template<class> class deviceField, typename T>
Foam::tmp<Foam::deviceSurfaceField<deviceField, T>> Foam::operator*
(
    const tmp<deviceSurfaceField<deviceField, T>>& tA,
    const tmp<deviceSurfaceField<deviceField, scalar>>& tB
)
{
    tmp<deviceSurfaceField<deviceField, T>> tC(tA.ref().clone());
    tC.ref() *= tB.ref();
    return tC;
}

template <template<class> class deviceField, typename T>
Foam::tmp<Foam::deviceSurfaceField<deviceField, T>> Foam::operator/
(
    const deviceSurfaceField<deviceField, T>& tA,
    const deviceSurfaceField<deviceField, scalar>& tB
)
{
    tmp<deviceSurfaceField<deviceField, T>> tC = tA.clone();
    tC.ref() /= tB;
    return tC;
}

// * * * * * * * * * * * * * Explicit instantiations  * * * * * * * * * * * //

#define makeValueSurfaceFieldGlobalOperator(deviceField, TypeA, TypeB, Op)               \
    template Foam::tmp<Foam::deviceSurfaceField<deviceField, TypeA>> Foam::operator Op ( \
        const Foam::deviceSurfaceField<deviceField, TypeA>& tA,                          \
        const TypeB& tB                                                                  \
    );

#define makeSurfaceFieldGlobalOperator(deviceField, TypeA, TypeB, Op)                    \
    template Foam::tmp<Foam::deviceSurfaceField<deviceField, TypeA>> Foam::operator Op ( \
        const Foam::deviceSurfaceField<deviceField, TypeA>& tA,                          \
        const Foam::deviceSurfaceField<deviceField, TypeB>& tB                           \
    );

#define maketmpSurfaceFieldGlobalOperator(deviceField, TypeA, TypeB, Op)                 \
    template Foam::tmp<Foam::deviceSurfaceField<deviceField, TypeA>> Foam::operator Op ( \
        const Foam::deviceSurfaceField<deviceField, TypeA>& tA,                          \
        const Foam::tmp<Foam::deviceSurfaceField<deviceField, TypeB>>& tB                \
    );

#define maketmptmpSurfaceFieldGlobalOperator(deviceField, TypeA, TypeB, Op)              \
    template Foam::tmp<Foam::deviceSurfaceField<deviceField, TypeA>> Foam::operator Op ( \
        const Foam::tmp<Foam::deviceSurfaceField<deviceField, TypeA>>& tA,               \
        const Foam::tmp<Foam::deviceSurfaceField<deviceField, TypeB>>& tB                \
    );

#define makeSurfaceFieldGlobalOperators(deviceField, Type)                   \
    makeSurfaceFieldGlobalOperator(deviceField, Type, Type, +)               \
    maketmpSurfaceFieldGlobalOperator(deviceField, Type, Type, +)            \
    maketmptmpSurfaceFieldGlobalOperator(deviceField, Type, Type, +)         \
    makeSurfaceFieldGlobalOperator(deviceField, Type, Type, -)               \
    maketmpSurfaceFieldGlobalOperator(deviceField, Type, Type, -)            \
    makeValueSurfaceFieldGlobalOperator(deviceField, Type, Foam::scalar, *)  \
    makeSurfaceFieldGlobalOperator(deviceField, Type, Foam::scalar, *)       \
    maketmpSurfaceFieldGlobalOperator(deviceField, Type, Foam::scalar, *)    \
    maketmptmpSurfaceFieldGlobalOperator(deviceField, Type, Foam::scalar, *) \
    makeSurfaceFieldGlobalOperator(deviceField, Type, Foam::scalar, /)

#define makeSurfaceField(deviceField, Type)                     \
    template class Foam::deviceSurfaceField<deviceField, Type>; \
    makeSurfaceFieldGlobalOperators(deviceField, Type)          \

#define makeSurfaceFields(deviceField)          \
    makeSurfaceField(deviceField, Foam::scalar) \
    makeSurfaceField(deviceField, Foam::vector) \
    makeSurfaceField(deviceField, Foam::tensor) \

#ifdef have_cuda
makeSurfaceFields(Foam::cudaField)
#else
makeSurfaceFields(Foam::cpuField)
#endif

// ************************************************************************* //

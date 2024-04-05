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
template <typename T>
Foam::deviceSurfaceField<T>::deviceSurfaceField
(
    const word& fieldName,
    const deviceMesh& mesh,
    GeometricField<T, fvsPatchField, surfaceMesh>& surfaceField
):
    Foam::deviceGeometricField::deviceGeometricField(fieldName, mesh),
    surfaceField_(&surfaceField),
    srcFaceData_(reinterpret_cast<T*>(surfaceField.data())),
    internalField_(mesh.nInternalFaces(), reinterpret_cast<T*>(surfaceField.data())),
    boundaryField_(internalField_, mesh, surfaceField.boundaryFieldRef(false)),
    field0Ptr_(nullptr),
    timeIndex_(surfaceField.timeIndex())
{};

// Default constructor (providing pointer to data)
template <typename T>
Foam::deviceSurfaceField<T>::deviceSurfaceField
(
    const word& fieldName,
    const deviceMesh& mesh,
    T* surfaceField
):
    Foam::deviceGeometricField::deviceGeometricField(fieldName, mesh),
    surfaceField_(nullptr),
    srcFaceData_(reinterpret_cast<T*>(surfaceField)),
    internalField_(mesh.nInternalFaces(), reinterpret_cast<T*>(surfaceField)),
    boundaryField_(internalField_, mesh),
    field0Ptr_(nullptr),
    timeIndex_(mesh.openFoamMesh().time().timeIndex())
{};

// Default constructor (initialized with no assigned values)
template <typename T>
Foam::deviceSurfaceField<T>::deviceSurfaceField
(
    const word& fieldName,
    const deviceMesh& mesh,
    const word patchFieldType
):
    Foam::deviceGeometricField::deviceGeometricField(fieldName, mesh),
    surfaceField_(nullptr),
    srcFaceData_(nullptr),
    internalField_(mesh.nInternalFaces(), Zero),
    boundaryField_(internalField_, mesh, Zero, patchFieldType),
    field0Ptr_(nullptr),
    timeIndex_(mesh.openFoamMesh().time().timeIndex())
{};

// constructor (initialized with a constant value)
template <typename T>
Foam::deviceSurfaceField<T>::deviceSurfaceField
(
    const word& fieldName,
    const deviceMesh& mesh,
    const T& value,
    const word patchFieldType
):
    Foam::deviceGeometricField::deviceGeometricField(fieldName, mesh),
    surfaceField_(nullptr),
    srcFaceData_(nullptr),
    internalField_(mesh.nInternalFaces(), value),
    boundaryField_(internalField_, mesh, value, patchFieldType),
    field0Ptr_(nullptr),
    timeIndex_(mesh.openFoamMesh().time().timeIndex())
{};

template <typename T>
Foam::deviceSurfaceField<T>::deviceSurfaceField
(
    const deviceSurfaceField<T>& sf
):
    Foam::deviceGeometricField::deviceGeometricField(sf.name(), sf.mesh()),
    surfaceField_(nullptr),
    srcFaceData_(nullptr),
    internalField_(sf.internalField()),
    boundaryField_(internalField_, sf.boundaryField()),
    field0Ptr_(nullptr),
    timeIndex_(sf.timeIndex())
{
}

template <typename T>
Foam::deviceSurfaceField<T>::deviceSurfaceField
(
    tmp<deviceSurfaceField<T>> svf
):
    Foam::deviceGeometricField::deviceGeometricField(svf.ref().name(), svf.ref().mesh()),
    surfaceField_(nullptr),
    srcFaceData_(nullptr),
    internalField_(svf.ref().internalField()),
    boundaryField_(internalField_, svf.ref().boundaryField()),
    field0Ptr_(nullptr),
    timeIndex_(svf.ref().timeIndex())
{
}

template <typename T>
Foam::deviceSurfaceField<T>::deviceSurfaceField
(
    const word name,
    tmp<deviceSurfaceField<T>> svf
):
    Foam::deviceGeometricField::deviceGeometricField(name, svf.ref().mesh()),
    surfaceField_(nullptr),
    srcFaceData_(nullptr),
    internalField_(svf.ref().internalField()),
    boundaryField_(internalField_, svf.ref().boundaryField()),
    field0Ptr_(nullptr),
    timeIndex_(svf.ref().timeIndex())
{
}


// * * * * * * * * * * * * * Destructors  * * * * * * * * * * * //

template <typename T>
Foam::deviceSurfaceField<T>::~deviceSurfaceField()
{
}

// * * * * * * * * * * * * * Public Member Functions  * * * * * * * * * * * //

template <typename T>
inline Foam::tmp<Foam::deviceSurfaceField<T>> Foam::deviceSurfaceField<T>::clone() const
{
    tmp<Foam::deviceSurfaceField<T>> fld
    (
        new Foam::deviceSurfaceField<T>(*this)
    );
    return fld;
}

template <typename T>
void Foam::deviceSurfaceField<T>::replace
(
    const label direction,
    const deviceSurfaceField<cmptType>& sf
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

template <typename T>
Foam::tmp<Foam::deviceSurfaceField<typename Foam::deviceSurfaceField<T>::cmptType>>
Foam::deviceSurfaceField<T>::component(const label direction) const
{
    tmp<deviceSurfaceField<cmptType>> tsf
    (
        new deviceSurfaceField<cmptType>
        (
            "sf-component",
            this->mesh()
        )
    );

    deviceSurfaceField<cmptType>& sf = tsf.ref();
    sf.internalField() = this->internalField_.component(direction);
    for (label patchi = 0; patchi < this->boundaryField_.numPatches(); ++patchi)
    {
        sf.boundaryField()[patchi] = this->boundaryField_[patchi].component(direction);
    }

    return tsf;
}

// Copies data in memory pool from OpenFOAM geometric surface field
template <typename T>
void Foam::deviceSurfaceField<T>::copyIn(const GeometricField<T, fvsPatchField, surfaceMesh>& fld)
{
    this->internalField_.copyIn(fld.cdata());
    this->boundaryField_.copyIn(fld.boundaryField());
    return;
}

// Copies data in memory pool from array
template <typename T>
void Foam::deviceSurfaceField<T>::copyIn(const T* const fld)
{
    this->internalField_.copyIn(fld);
    this->boundaryField_.copyIn(fld+this->mesh_.nInternalFaces());
    return;
}

// Copies data from memory pool to OpenFOAM geometric surface field
template <typename T>
void Foam::deviceSurfaceField<T>::copyOut(GeometricField<T, fvsPatchField, surfaceMesh>& fld)
{
    this->internalField_.copyOut(fld.data());
    this->boundaryField_.copyOut(fld.boundaryFieldRef(false));
    return;
}

// Copies data from memory pool to array
template <typename T>
void Foam::deviceSurfaceField<T>::copyOut(T* const fld)
{
    this->internalField_.copyOut(fld);
    this->boundaryField_.copyOut(fld+this->mesh_.nInternalFaces());
    return;
}

//- Store the old-time field
template <typename T>
void Foam::deviceSurfaceField<T>::storeOldTimes() const
{
    if
    (
        field0Ptr_
        && this->timeIndex_ != this->mesh().openFoamMesh().time().timeIndex()
        && !this->name().ends_with("_0")
    )
    {
        storeOldTime();
        this->timeIndex_ = this->mesh().openFoamMesh().time().timeIndex();
    }
}

//- Store the old-time field
template <typename T>
void Foam::deviceSurfaceField<T>::storeOldTime() const
{
//        if (field0Ptr_->timeIndex_ < this->timeIndex_)
//        {
//        }
    if (field0Ptr_)
    {

        field0Ptr_->storeOldTime();
        field0Ptr_->internalField_ = this->internalField_;
        label numPatches = this->mesh_.boundaryMesh().size();
        for (label patchi = 0; patchi < numPatches; ++patchi)
        {
            field0Ptr_->boundaryField_[patchi] = this->boundaryField_[patchi];
        }
        field0Ptr_->timeIndex_ = this->timeIndex_;
    }
}

//- Return non-const old time field
template <typename T>
const Foam::deviceSurfaceField<T>& Foam::deviceSurfaceField<T>::oldTime() const
{
    if (!field0Ptr_)
    {
        if (surfaceField_)
        {
            field0Ptr_ = new deviceSurfaceField<T>
            (
                this->name_ + "_0",
                this->mesh_,
                this->surfaceField_->oldTime()
            );
        }
        else
        {
            field0Ptr_ = new deviceSurfaceField<T>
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

template <typename T>
Foam::deviceSurfaceField<T>&
Foam::deviceSurfaceField<T>::oldTime()
{
    static_cast<const deviceSurfaceField<T>&>(*this)
        .oldTime();

    return *field0Ptr_;
}

template <typename T>
void Foam::deviceSurfaceField<T>::correctBoundaryConditions()
{
    // this->setUpToDate();
    storeOldTimes();
    boundaryField_.evaluate();
}


// Reset to zero the field and the boundary patches
template <typename T>
void Foam::deviceSurfaceField<T>::reset()
{
    NotImplemented;
    return;
};

// * * * * * * * * * * * * * Member operators  * * * * * * * * * * * //

template <typename T>
void Foam::deviceSurfaceField<T>::negate()
{
    internalField().negate();
    boundaryField().negate();
}

template <typename T>
void Foam::deviceSurfaceField<T>::operator=
(
    const Foam::deviceSurfaceField<T>& sf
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
template <typename T>
void Foam::deviceSurfaceField<T>::operator+=
(
    const Foam::deviceSurfaceField<T>& sf
)
{
    this->internalField_ += sf.internalField();
    label numPatches = this->boundaryField_.numPatches();
    for (label patchi=0; patchi<numPatches; ++patchi)
    {
        this->boundaryField_[patchi] += sf.boundaryField()[patchi];
    }
}

template <typename T>
void Foam::deviceSurfaceField<T>::operator-=
(
    const Foam::deviceSurfaceField<T>& sf
)
{
    this->internalField_ -= sf.internalField();
    label numPatches = this->boundaryField_.numPatches();
    for (label patchi=0; patchi<numPatches; ++patchi)
    {
        this->boundaryField_[patchi] -= sf.boundaryField()[patchi];
    }
}

template <typename T>
void Foam::deviceSurfaceField<T>::operator*=
(
    const Foam::deviceSurfaceField<scalar>& sf
)
{
    this->internalField_ *= sf.internalField();
    label numPatches = this->boundaryField_.numPatches();
    for (label patchi=0; patchi<numPatches; ++patchi)
    {
        this->boundaryField_[patchi] *= sf.boundaryField()[patchi];
    }
}

template <typename T>
void Foam::deviceSurfaceField<T>::operator*=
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

template <typename T>
void Foam::deviceSurfaceField<T>::operator/=
(
    const Foam::deviceSurfaceField<scalar>& sf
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

template <typename T>
Foam::tmp<Foam::deviceSurfaceField<T>> Foam::operator+
(
    const deviceSurfaceField<T>& tA,
    const deviceSurfaceField<T>& tB
)
{
    tmp<deviceSurfaceField<T>> tC(tA.clone());
    tC.ref() += tB;
    return tC;
}

template <typename T>
Foam::tmp<Foam::deviceSurfaceField<T>> Foam::operator+
(
    const deviceSurfaceField<T>& tA,
    const tmp<deviceSurfaceField<T>>& tB
)
{
    tmp<deviceSurfaceField<T>> tC(tA.clone());
    tC.ref() += tB();
    return tC;
}

template <typename T>
Foam::tmp<Foam::deviceSurfaceField<T>> Foam::operator+
(
    const tmp<deviceSurfaceField<T>>& tA,
    const tmp<deviceSurfaceField<T>>& tB
)
{
    tmp<deviceSurfaceField<T>> tC(tA().clone());
    tC.ref() += tB();
    return tC;
}

template <typename T>
Foam::tmp<Foam::deviceSurfaceField<T>> Foam::operator-
(
    const deviceSurfaceField<T>& tA,
    const deviceSurfaceField<T>& tB
)
{
    tmp<deviceSurfaceField<T>> tC(tA.clone());
    tC.ref() -= tB;
    return tC;
}

template <typename T>
Foam::tmp<Foam::deviceSurfaceField<T>> Foam::operator-
(
    const deviceSurfaceField<T>& tA,
    const tmp<deviceSurfaceField<T>>& tB
)
{
    tmp<deviceSurfaceField<T>> tC(tA.clone());
    tC.ref() -= tB();
    return tC;
}

template <typename T>
Foam::tmp<Foam::deviceSurfaceField<T>> Foam::operator-
(
    const tmp<deviceSurfaceField<T>>& tA,
    const tmp<deviceSurfaceField<T>>& tB
)
{
    tmp<deviceSurfaceField<T>> tC(tA().clone());
    tC.ref() -= tB();
    return tC;
}

template <typename T>
Foam::tmp<Foam::deviceSurfaceField<T>> Foam::operator*
(
    const deviceSurfaceField<T>& tA,
    const scalar& tB
)
{
    tmp<deviceSurfaceField<T>> tC(tA.clone());
    tC.ref() *= tB;
    return tC;
}

template <typename T>
Foam::tmp<Foam::deviceSurfaceField<T>> Foam::operator*
(
    const tmp<deviceSurfaceField<T>>& tA,
    const scalar& tB
)
{
    tmp<deviceSurfaceField<T>> tC(tA().clone());
    tC.ref() *= tB;
    return tC;
}


template <typename T>
Foam::tmp<Foam::deviceSurfaceField<T>> Foam::operator*
(
    const deviceSurfaceField<T>& tA,
    const deviceSurfaceField<scalar>& tB
)
{
    tmp<deviceSurfaceField<T>> tC(tA.clone());
    tC.ref() *= tB;
    return tC;
}

template <typename T>
Foam::tmp<Foam::deviceSurfaceField<T>> Foam::operator*
(
    const deviceSurfaceField<T>& tA,
    const tmp<deviceSurfaceField<scalar>>& tB
)
{
    tmp<deviceSurfaceField<T>> tC(tA.clone());
    tC.ref() *= tB.ref();
    return tC;
}

template <typename T>
Foam::tmp<Foam::deviceSurfaceField<T>> Foam::operator*
(
    const tmp<deviceSurfaceField<T>>& tA,
    const tmp<deviceSurfaceField<scalar>>& tB
)
{
    tmp<deviceSurfaceField<T>> tC(tA().clone());
    tC.ref() *= tB();
    return tC;
}

template <typename T>
Foam::tmp<Foam::deviceSurfaceField<T>> Foam::operator/
(
    const deviceSurfaceField<T>& tA,
    const deviceSurfaceField<scalar>& tB
)
{
    tmp<deviceSurfaceField<T>> tC = tA.clone();
    tC.ref() /= tB;
    return tC;
}

// * * * * * * * * * * * * * Explicit instantiations  * * * * * * * * * * * //

#define makeValueSurfaceFieldGlobalOperator(TypeA, TypeB, Op)               \
    template Foam::tmp<Foam::deviceSurfaceField<TypeA>> Foam::operator Op ( \
        const Foam::deviceSurfaceField<TypeA>& tA,                          \
        const TypeB& tB                                                                  \
    );

#define maketmpValueSurfaceFieldGlobalOperator(TypeA, TypeB, Op)               \
    template Foam::tmp<Foam::deviceSurfaceField<TypeA>> Foam::operator Op ( \
        const Foam::tmp<Foam::deviceSurfaceField<TypeA>>& tA,                          \
        const TypeB& tB                                                                  \
    );

#define makeSurfaceFieldGlobalOperator(TypeA, TypeB, Op)                    \
    template Foam::tmp<Foam::deviceSurfaceField<TypeA>> Foam::operator Op ( \
        const Foam::deviceSurfaceField<TypeA>& tA,                          \
        const Foam::deviceSurfaceField<TypeB>& tB                           \
    );

#define maketmpSurfaceFieldGlobalOperator(TypeA, TypeB, Op)                 \
    template Foam::tmp<Foam::deviceSurfaceField<TypeA>> Foam::operator Op ( \
        const Foam::deviceSurfaceField<TypeA>& tA,                          \
        const Foam::tmp<Foam::deviceSurfaceField<TypeB>>& tB                \
    );

#define maketmptmpSurfaceFieldGlobalOperator(TypeA, TypeB, Op)              \
    template Foam::tmp<Foam::deviceSurfaceField<TypeA>> Foam::operator Op ( \
        const Foam::tmp<Foam::deviceSurfaceField<TypeA>>& tA,               \
        const Foam::tmp<Foam::deviceSurfaceField<TypeB>>& tB                \
    );

#define makeSurfaceFieldGlobalOperators(Type)                   \
    makeSurfaceFieldGlobalOperator(Type, Type, +)               \
    maketmpSurfaceFieldGlobalOperator(Type, Type, +)            \
    maketmptmpSurfaceFieldGlobalOperator(Type, Type, +)         \
    makeSurfaceFieldGlobalOperator(Type, Type, -)               \
    maketmpSurfaceFieldGlobalOperator(Type, Type, -)            \
    makeValueSurfaceFieldGlobalOperator(Type, Foam::scalar, *)  \
    maketmpValueSurfaceFieldGlobalOperator(Type, Foam::scalar, *)  \
    makeSurfaceFieldGlobalOperator(Type, Foam::scalar, *)       \
    maketmpSurfaceFieldGlobalOperator(Type, Foam::scalar, *)    \
    maketmptmpSurfaceFieldGlobalOperator(Type, Foam::scalar, *) \
    maketmptmpSurfaceFieldGlobalOperator(Type, Type, -)         \
    makeSurfaceFieldGlobalOperator(Type, Foam::scalar, /)

#define makeSurfaceField(Type)                     \
    template class Foam::deviceSurfaceField<Type>; \
    makeSurfaceFieldGlobalOperators(Type)          \

makeSurfaceField(Foam::scalar)
makeSurfaceField(Foam::vector)
makeSurfaceField(Foam::tensor)

// ************************************************************************* //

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

#include "deviceGeometricField.H"


// * * * * * * * * * * * * * * * Constructors  * * * * * * * * * * * * * * * //

// Default constructor (providing geometric field)
template <class Type, class GeoMesh>
Foam::deviceGeometricField<Type, GeoMesh>::deviceGeometricField
(
    const word& fieldName,
    const deviceMesh& mesh,
    GeometricField<T, fvPatchField, volMesh>& geometricField
):
    name_(fieldName),
    mesh_(mesh),
    geometricField_(&geometricField),
    srcCellData_(reinterpret_cast<T*>(geometricField.data())),
    internalField_(mesh.nCells(), reinterpret_cast<Type*>(geometricField.data())),
    boundaryField_(internalField_, mesh, geometricField.boundaryFieldRef(false)),
    field0Ptr_(nullptr),
    timeIndex_(geometricField.timeIndex())
{
}

// Default constructor (providing pointer to data)
template <class Type, class GeoMesh>
Foam::deviceGeometricField<Type, GeoMesh>::deviceGeometricField
(
    const word& fieldName,
    const deviceMesh& mesh,
    Type* geometricField
):
    name_(fieldName),
    mesh_(mesh),
    geometricField_(nullptr),
    srcCellData_(geometricField),
    internalField_(mesh.nCells(), geometricField),
    boundaryField_(internalField_, mesh),
    field0Ptr_(nullptr),
    timeIndex_(mesh.openFoamMesh().time().timeIndex())
{
}

// Default constructor (initialized with no assigned values)
template <class Type, class GeoMesh>
Foam::deviceGeometricField<Type, GeoMesh>::deviceGeometricField
(
    const word& fieldName,
    const deviceMesh& mesh,
    const word patchFieldType
):
    name_(fieldName),
    mesh_(mesh),
    geometricField_(nullptr),
    srcCellData_(nullptr),
    internalField_(mesh.nCells(), Zero),
    boundaryField_(internalField_, mesh, Zero, patchFieldType),
    field0Ptr_(nullptr),
    timeIndex_(mesh.openFoamMesh().time().timeIndex())
{
}

// constructor (initialized with a constant value)
template <class Type, class GeoMesh>
Foam::deviceGeometricField<Type, GeoMesh>::deviceGeometricField
(
    const word& fieldName,
    const deviceMesh& mesh,
    const Type& value,
    const word patchFieldType
):
    name_(fieldName),
    mesh_(mesh),
    geometricField_(nullptr),
    srcCellData_(nullptr),
    internalField_(mesh.nCells(), value),
    boundaryField_(internalField_, mesh, value, patchFieldType),
    field0Ptr_(nullptr),
    timeIndex_(mesh.openFoamMesh().time().timeIndex())
{
}

template <class Type, class GeoMesh>
Foam::deviceGeometricField<Type, GeoMesh>::deviceGeometricField
(
    const deviceGeometricField<Type, GeoMesh>& vf
):
    name_(vf.name()),
    mesh_(vf.mesh()),
    geometricField_(nullptr),
    srcCellData_(nullptr),
    internalField_(vf.internalField()),
    boundaryField_(internalField_, vf.boundaryField()),
    field0Ptr_(nullptr),
    timeIndex_(vf.timeIndex())
{
}

template <class Type, class GeoMesh>
Foam::deviceGeometricField<Type, GeoMesh>::deviceGeometricField
(
    tmp<deviceGeometricField<Type, GeoMesh>> tvf
):
    name_(tvf.ref().name()),
    mesh_(tvf.ref().mesh()),
    geometricField_(nullptr),
    srcCellData_(nullptr),
    internalField_(tvf.ref().internalField()),
    boundaryField_(internalField_, tvf.ref().boundaryField()),
    field0Ptr_(nullptr),
    timeIndex_(tvf.ref().timeIndex())
{
}

template <class Type, class GeoMesh>
Foam::deviceGeometricField<Type, GeoMesh>::deviceGeometricField
(
    const word name,
    tmp<deviceGeometricField<Type, GeoMesh>> vf
):
    name_(name),
    mesh_(vf.ref().mesh()),
    geometricField_(nullptr),
    srcCellData_(nullptr),
    internalField_(vf.ref().internalField()),
    boundaryField_(internalField_, vf.ref().boundaryField()),
    field0Ptr_(nullptr),
    timeIndex_(vf.ref().timeIndex())
{
}

// * * * * * * * * * * * * * Destructor  * * * * * * * * * * * //

// Destructor of the class (clear memory)
template <class Type, class GeoMesh>
Foam::deviceGeometricField<Type, GeoMesh>::~deviceGeometricField()
{
    if (field0Ptr_)
        delete field0Ptr_;
}

// * * * * * * * * * * * * * Public Member Functions  * * * * * * * * * * * //

template <class Type, class GeoMesh>
bool Foam::deviceGeometricField<Type, GeoMesh>::needReference() const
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

template <class Type, class GeoMesh>
void Foam::deviceGeometricField<Type, GeoMesh>::replace
(
    const label direction,
    const deviceGeometricField<cmptType>& vf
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

template <class Type, class GeoMesh>
void Foam::deviceGeometricField<Type, GeoMesh>::replace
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

template <class Type, class GeoMesh>
Foam::tmp<Foam::deviceGeometricField<typename Foam::deviceGeometricField<Type, GeoMesh>::cmptType>>
Foam::deviceGeometricField<Type, GeoMesh>::component(const label direction) const
{
    tmp<deviceGeometricField<cmptType>> tvf
    (
        new deviceGeometricField<cmptType>
        (
            "vf-component",
            this->mesh()
        )
    );

    deviceGeometricField<cmptType>& vf = tvf.ref();
    vf.internalField() = this->internalField_.component(direction);
    for (label patchi = 0; patchi < this->boundaryField_.numPatches(); ++patchi)
    {
        vf.boundaryField()[patchi] = this->boundaryField_[patchi].component(direction);
    }

    return tvf;
}

// Copies data in memory pool from OpenFOAM geometric volume field
template <class Type, class GeoMesh>
void Foam::deviceGeometricField<Type, GeoMesh>::copyIn
(
    const GeometricField<T, fvPatchField, volMesh>& fld
)
{
    this->internalField_.copyIn(fld.cdata());
    this->boundaryField_.copyIn(fld.boundaryField());
    return;
}

// Copies data in memory pool from array
template <class Type, class GeoMesh>
void Foam::deviceGeometricField<Type, GeoMesh>::copyIn(const T* const fld)
{
    this->internalField_.copyIn(fld);
    this->boundaryField_.copyIn(fld+this->mesh_.nCells());
    return;
}

// Copies data from memory pool to OpenFOAM geometric volume field
template <class Type, class GeoMesh>
void Foam::deviceGeometricField<Type, GeoMesh>::copyOut
(
    GeometricField<T, fvPatchField, volMesh>& fld
)
{
    this->internalField_.copyOut(fld.data());
    this->boundaryField_.copyOut(fld.boundaryFieldRef(false));
    return;
}

// Copies data from memory pool to array
template <class Type, class GeoMesh>
void Foam::deviceGeometricField<Type, GeoMesh>::copyOut(T* const fld)
{
    this->internalField_.copyOut(fld);
    this->boundaryField_.copyOut(fld+this->mesh_.nCells());
    return;
}

//- Store the old-time field
template <class Type, class GeoMesh>
void Foam::deviceGeometricField<Type, GeoMesh>::storeOldTimes() const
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
template <class Type, class GeoMesh>
void Foam::deviceGeometricField<Type, GeoMesh>::storeOldTime() const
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
template <class Type, class GeoMesh>
const Foam::deviceGeometricField<Type, GeoMesh>& Foam::deviceGeometricField<Type, GeoMesh>::oldTime() const
{
    if (!field0Ptr_)
    {
        if (volumeField_)
        {
            field0Ptr_ = new deviceGeometricField<Type, GeoMesh>
            (
                this->name_ + "_0",
                this->mesh_,
                this->volumeField_->oldTime()
            );
        }
        else
        {
            field0Ptr_ = new deviceGeometricField<Type, GeoMesh>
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

template <class Type, class GeoMesh>
Foam::deviceGeometricField<Type, GeoMesh>&
Foam::deviceGeometricField<Type, GeoMesh>::oldTime()
{
    static_cast<const deviceGeometricField<Type, GeoMesh>&>(*this)
        .oldTime();

    return *field0Ptr_;
}

template <class Type, class GeoMesh>
void Foam::deviceGeometricField<Type, GeoMesh>::correctBoundaryConditions()
{
    // this->setUpToDate();
    storeOldTimes();
    boundaryField_.evaluate();
}

template <class Type, class GeoMesh>
void Foam::deviceGeometricField<Type, GeoMesh>::setRefValue( label refCell, scalar refValue )
{
    NotImplemented;
    return;
}

// Reset to zero the field and the boundary patches
template <class Type, class GeoMesh>
void Foam::deviceGeometricField<Type, GeoMesh>::reset()
{
    NotImplemented;
    return;
}

template <class Type, class GeoMesh>
Foam::deviceGeometricField<Type, GeoMesh>&
Foam::deviceGeometricField<Type, GeoMesh>::reciprocal()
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

template <class Type, class GeoMesh>
inline Foam::tmp<Foam::deviceGeometricField<Type, GeoMesh>> Foam::deviceGeometricField<Type, GeoMesh>::clone() const
{
    tmp<Foam::deviceGeometricField<Type, GeoMesh>> fld
    (
        new Foam::deviceGeometricField<Type, GeoMesh>(*this)
    );
    return fld;
}

template <class Type, class GeoMesh>
void Foam::deviceGeometricField<Type, GeoMesh>::operator=
(
    const Foam::deviceGeometricField<Type, GeoMesh>& vf
)
{
    this->internalField_ = vf.internalField();
    label numPatches = this->boundaryField_.numPatches();
    for (label patchi=0; patchi<numPatches; ++patchi)
    {
        this->boundaryField_[patchi] = vf.boundaryField()[patchi];
    }
}

template <class Type, class GeoMesh>
void Foam::deviceGeometricField<Type, GeoMesh>::operator+=
(
    const Foam::deviceGeometricField<Type, GeoMesh>& vf
)
{
    this->internalField_ += vf.internalField();
    label numPatches = this->boundaryField_.numPatches();
    for (label patchi=0; patchi<numPatches; ++patchi)
    {
        this->boundaryField_[patchi] += vf.boundaryField()[patchi];
    }
}

template <class Type, class GeoMesh>
void Foam::deviceGeometricField<Type, GeoMesh>::operator-=
(
    const Foam::deviceGeometricField<Type, GeoMesh>& vf
)
{
    this->internalField_ -= vf.internalField();
    label numPatches = this->boundaryField_.numPatches();
    for (label patchi=0; patchi<numPatches; ++patchi)
    {
        this->boundaryField_[patchi] -= vf.boundaryField()[patchi];
    }
}

template <class Type, class GeoMesh>
void Foam::deviceGeometricField<Type, GeoMesh>::operator*=
(
    const Foam::deviceVolScalarField& vf
)
{
    this->internalField_ *= vf.internalField();
    label numPatches = this->boundaryField_.numPatches();
    for (label patchi=0; patchi<numPatches; ++patchi)
    {
        this->boundaryField_[patchi] *= vf.boundaryField()[patchi];
    }
}

template <class Type, class GeoMesh>
void Foam::deviceGeometricField<Type, GeoMesh>::operator*=
(
    const scalar& vf
)
{
    this->internalField_ *= vf;
    label numPatches = this->boundaryField_.numPatches();
    for (label patchi=0; patchi<numPatches; ++patchi)
    {
        this->boundaryField_[patchi] *= vf;
    }
}


template <class Type, class GeoMesh>
void Foam::deviceGeometricField<Type, GeoMesh>::operator/=(const deviceField<scalar>& fld)
{
    this->internalField_ /= fld;
}

// * * * * * * * * * * * * * * * Global Operators  * * * * * * * * * * * * * //

template <class Type, class GeoMesh>
Foam::tmp<Foam::deviceGeometricField<Type, GeoMesh>> Foam::operator-
(
    const tmp<deviceGeometricField<Type, GeoMesh>>& tA
)
{
    tmp<deviceGeometricField<Type, GeoMesh>> tC(tA.ptr());

    tC.ref().internalField().negate();
    label numPatches = tC.ref().boundaryField().numPatches();
    for (label patchi=0; patchi<numPatches; ++patchi)
    {
        tC.ref().boundaryField()[patchi].negate();
    }

    return tC;
}

template <class Type, class GeoMesh>
Foam::tmp<Foam::deviceGeometricField<Type, GeoMesh>> Foam::operator+
(
    const deviceGeometricField<Type, GeoMesh>& tA,
    const deviceGeometricField<Type, GeoMesh>& tB
)
{
    tmp<deviceGeometricField<Type, GeoMesh>> tC = tA.clone();
    tC.ref() += tB;
    return tC;
}

template <class Type, class GeoMesh>
Foam::tmp<Foam::deviceGeometricField<Type, GeoMesh>> Foam::operator+
(
    const deviceGeometricField<Type, GeoMesh>& tA,
    const tmp<deviceGeometricField<Type, GeoMesh>>& tB
)
{
    tmp<deviceGeometricField<Type, GeoMesh>> tC = tA.clone();
    tC.ref() += tB.ref();
    return tC;
}

template <class Type, class GeoMesh>
Foam::tmp<Foam::deviceGeometricField<Type, GeoMesh>> Foam::operator+
(
    const tmp<deviceGeometricField<Type, GeoMesh>>& tA,
    const tmp<deviceGeometricField<Type, GeoMesh>>& tB
)
{
    tmp<deviceGeometricField<Type, GeoMesh>> tC = tA().clone();
    tC.ref() += tB();
    return tC;
}

template <class Type, class GeoMesh>
Foam::tmp<Foam::deviceGeometricField<Type, GeoMesh>> Foam::operator-
(
    const deviceGeometricField<Type, GeoMesh>& tA,
    const deviceGeometricField<Type, GeoMesh>& tB
)
{
    tmp<deviceGeometricField<Type, GeoMesh>> tC = tA.clone();
    tC.ref() -= tB;
    return tC;
}

template <class Type, class GeoMesh>
Foam::tmp<Foam::deviceGeometricField<Type, GeoMesh>> Foam::operator-
(
    const deviceGeometricField<Type, GeoMesh>& tA,
    const tmp<deviceGeometricField<Type, GeoMesh>>& tB
)
{
    tmp<deviceGeometricField<Type, GeoMesh>> tC = tA.clone();
    tC.ref() -= tB.ref();
    return tC;
}

template <class Type, class GeoMesh>
Foam::tmp<Foam::deviceGeometricField<Type, GeoMesh>> Foam::operator-
(
    const tmp<deviceGeometricField<Type, GeoMesh>>& tA,
    const tmp<deviceGeometricField<Type, GeoMesh>>& tB
)
{
    tmp<deviceGeometricField<Type, GeoMesh>> tC = tA().clone();
    tC.ref() -= tB();
    return tC;
}

template <class Type, class GeoMesh>
Foam::tmp<Foam::deviceGeometricField<Type, GeoMesh>> Foam::operator*
(
    const deviceGeometricField<Type, GeoMesh>& tA,
    const deviceVolScalarField& tB
)
{
    tmp<deviceGeometricField<Type, GeoMesh>> tC = tA.clone();
    tC.ref() *= tB;
    return tC;
}

template <class Type, class GeoMesh>
Foam::tmp<Foam::deviceGeometricField<Type, GeoMesh>> Foam::operator*
(
    const deviceGeometricField<Type, GeoMesh>& tA,
    const scalar& tB
)
{
    tmp<deviceGeometricField<Type, GeoMesh>> tC = tA.clone();
    tC.ref() *= tB;
    return tC;
}


template <class Type, class GeoMesh>
Foam::tmp<Foam::deviceGeometricField<Type, GeoMesh>> Foam::operator*
(
    const deviceVolScalarField& tA,
    const tmp<deviceGeometricField<Type, GeoMesh>>& tB
)
{
    tmp<deviceGeometricField<Type, GeoMesh>> tC = tB.ref().clone();
    tC.ref() *= tA;
    return tC;
}

// * * * * * * * * * * * * * Private Member Functions  * * * * * * * * * * * //

// * * * * * * * * * * * * * Non-member functions  * * * * * * * * * * * //

// * * * * * * * * * * * * * Explicit instantiations  * * * * * * * * * * * //

#define maketmpVolumeFieldUnaryGlobalOperator(TypeA, Op)                    \
    template Foam::tmp<Foam::deviceGeometricField<TypeA>> Foam::operator Op (  \
        const tmp<Foam::deviceGeometricField<TypeA>>& tA                       \
    );

#define makeVolumeFieldGlobalOperator(TypeA, TypeB, Op)                    \
    template Foam::tmp<Foam::deviceGeometricField<TypeA>> Foam::operator Op ( \
        const Foam::deviceGeometricField<TypeA>& tA,                          \
        const Foam::deviceGeometricField<TypeB>& tB                           \
    );

#define maketmpVolumeFieldGlobalOperator(TypeA, TypeB, Op)                  \
    template Foam::tmp<Foam::deviceGeometricField<TypeB>> Foam::operator Op (  \
        const Foam::deviceGeometricField<TypeA>& tA,                           \
        const tmp<Foam::deviceGeometricField<TypeB>>& tB                       \
    );

#define maketmptmpVolumeFieldGlobalOperator(TypeA, TypeB, Op)              \
    template Foam::tmp<Foam::deviceGeometricField<TypeB>> Foam::operator Op ( \
        const Foam::tmp<Foam::deviceGeometricField<TypeA>>& tA,               \
        const Foam::tmp<Foam::deviceGeometricField<TypeB>>& tB                \
    );

#define makeVolumeFieldCmptGlobalOperator(TypeA, TypeB, Op)              \
    template Foam::tmp<Foam::deviceGeometricField<TypeA>> Foam::operator Op ( \
        const Foam::deviceGeometricField<TypeA>& tA,               \
        const TypeB& tB                \
    );
#define makeVolumeFieldGlobalOperators(Type)                \
    makeVolumeFieldGlobalOperator(Type, Type, +)            \
    maketmpVolumeFieldGlobalOperator(Type, Type, +)         \
    maketmptmpVolumeFieldGlobalOperator(Type, Type, +)      \
    maketmptmpVolumeFieldGlobalOperator(Type, Type, -)      \
    makeVolumeFieldGlobalOperator(Type, Type, -)            \
    maketmpVolumeFieldGlobalOperator(Type, Type, -)         \
    maketmpVolumeFieldUnaryGlobalOperator(Type , -)         \
    makeVolumeFieldGlobalOperator(Type, Foam::scalar, *)    \
    makeVolumeFieldCmptGlobalOperator(Type, Foam::scalar, *)    \
    maketmpVolumeFieldGlobalOperator(Foam::scalar, Type, *)

#define makeVolumeField(Type)                     \
    template class Foam::deviceGeometricField<Type>; \
    makeVolumeFieldGlobalOperators(Type)          \

makeVolumeField(Foam::scalar)
makeVolumeField(Foam::vector)
makeVolumeField(Foam::tensor)

// ************************************************************************* //

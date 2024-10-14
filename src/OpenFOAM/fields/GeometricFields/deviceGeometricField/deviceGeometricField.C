/*---------------------------------------------------------------------------*\
-------------------------------------------------------------------------------
    Copyright (C) 2023-2024 CINECA
    Copyright (C) 2011-2017 OpenFOAM Foundation
    Copyright (C) 2015-2023 OpenCFD Ltd.
-------------------------------------------------------------------------------
License
    This file is part of zeptoFOAM.

    zeptoFOAM is free software: you can redistribute it and/or modify
    it under the terms of the GNU General Public License as published by
    the Free Software Foundation, either version 3 of the License, or
    (at your option) any later version.

    zeptoFOAM is distributed in the hope that it will be useful, but
    WITHOUT ANY WARRANTY; without even the implied warranty of MERCHANTABILITY
    or FITNESS FOR A PARTICULAR PURPOSE.  See the GNU General Public License
    for more details.

    You should have received a copy of the GNU General Public License
    along with zeptoFOAM.
    If not, see <http://www.gnu.org/licenses/>.

\*---------------------------------------------------------------------------*/

#include "deviceGeometricField.H"
#include "fvPatchField.H"
#include "fvsPatchField.H"
#include "volMesh.H"
#include "surfaceMesh.H"

#define makedeviceGeometricField(Type)                                                                 \
    typedef Foam::deviceGeometricField<Foam::Type, Foam::fvPatchField, Foam::volMesh> SSv##Type;       \
    typedef Foam::deviceGeometricField<Foam::Type, Foam::fvsPatchField, Foam::surfaceMesh> SSs##Type;  \
    defineTemplateTypeNameAndDebug(SSv##Type, 0);                                                      \
    defineTemplateTypeNameAndDebug(SSs##Type, 0);

makedeviceGeometricField(scalar)
makedeviceGeometricField(vector)
makedeviceGeometricField(tensor)


// * * * * * * * * * * * * * * * Constructors  * * * * * * * * * * * * * * * //

// Default constructor (providing geometric field)
template <class Type, template<class> class PatchField, class GeoMesh>
Foam::deviceGeometricField<Type, PatchField, GeoMesh>::deviceGeometricField
(
    const word& fieldName,
    const deviceMesh& mesh,
    GeometricField<Type, PatchField, GeoMesh>& geometricField
):
    name_(fieldName),
    mesh_(mesh),
    geometricField_(&geometricField),
    srcCellData_(reinterpret_cast<Type*>(geometricField.data())),
    internalField_(GeoMesh::size(mesh.openFoamMesh()), reinterpret_cast<Type*>(geometricField.data())),
    boundaryField_(internalField_, mesh, geometricField.boundaryFieldRef(false)),
    field0Ptr_(nullptr),
    fieldPrevIterPtr_(nullptr),
    timeIndex_(geometricField.timeIndex())
{
}

// Default constructor (providing pointer to data)
template <class Type, template<class> class PatchField, class GeoMesh>
Foam::deviceGeometricField<Type, PatchField, GeoMesh>::deviceGeometricField
(
    const word& fieldName,
    const deviceMesh& mesh,
    Type* geometricField
):
    name_(fieldName),
    mesh_(mesh),
    geometricField_(nullptr),
    srcCellData_(geometricField),
    internalField_(GeoMesh::size(mesh.openFoamMesh()), geometricField),
    boundaryField_(internalField_, mesh),
    field0Ptr_(nullptr),
    fieldPrevIterPtr_(nullptr),
    timeIndex_(mesh.openFoamMesh().time().timeIndex())
{
}

// Default constructor (initialized with no assigned values)
template <class Type, template<class> class PatchField, class GeoMesh>
Foam::deviceGeometricField<Type, PatchField, GeoMesh>::deviceGeometricField
(
    const word& fieldName,
    const deviceMesh& mesh,
    const word patchFieldType
):
    name_(fieldName),
    mesh_(mesh),
    geometricField_(nullptr),
    srcCellData_(nullptr),
    internalField_(GeoMesh::size(mesh.openFoamMesh()), Zero),
    boundaryField_(internalField_, mesh, Zero, patchFieldType),
    field0Ptr_(nullptr),
    fieldPrevIterPtr_(nullptr),
    timeIndex_(mesh.openFoamMesh().time().timeIndex())
{
}

// constructor (initialized with a constant value)
template <class Type, template<class> class PatchField, class GeoMesh>
Foam::deviceGeometricField<Type, PatchField, GeoMesh>::deviceGeometricField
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
    internalField_(GeoMesh::size(mesh.openFoamMesh()), value),
    boundaryField_(internalField_, mesh, value, patchFieldType),
    field0Ptr_(nullptr),
    fieldPrevIterPtr_(nullptr),
    timeIndex_(mesh.openFoamMesh().time().timeIndex())
{
}

template <class Type, template<class> class PatchField, class GeoMesh>
Foam::deviceGeometricField<Type, PatchField, GeoMesh>::deviceGeometricField
(
    const deviceGeometricField<Type, PatchField, GeoMesh>& vf
):
    name_(vf.name()),
    mesh_(vf.mesh()),
    geometricField_(nullptr),
    srcCellData_(nullptr),
    internalField_(vf.internalField()),
    boundaryField_(internalField_, vf.boundaryField()),
    field0Ptr_(nullptr),
    fieldPrevIterPtr_(nullptr),
    timeIndex_(vf.timeIndex())
{
}

template <class Type, template<class> class PatchField, class GeoMesh>
Foam::deviceGeometricField<Type, PatchField, GeoMesh>::deviceGeometricField
(
    tmp<deviceGeometricField<Type, PatchField, GeoMesh>> tvf
):
    name_(tvf.ref().name()),
    mesh_(tvf.ref().mesh()),
    geometricField_(nullptr),
    srcCellData_(nullptr),
    internalField_(tvf.ref().internalField()),
    boundaryField_(internalField_, tvf.ref().boundaryField()),
    field0Ptr_(nullptr),
    fieldPrevIterPtr_(nullptr),
    timeIndex_(tvf.ref().timeIndex())
{
}

template <class Type, template<class> class PatchField, class GeoMesh>
Foam::deviceGeometricField<Type, PatchField, GeoMesh>::deviceGeometricField
(
    const word name,
    tmp<deviceGeometricField<Type, PatchField, GeoMesh>> vf
):
    name_(name),
    mesh_(vf.cref().mesh()),
    geometricField_(nullptr),
    srcCellData_(nullptr),
    internalField_(vf.cref().internalField()),
    boundaryField_(internalField_, vf.cref().boundaryField()),
    field0Ptr_(nullptr),
    fieldPrevIterPtr_(nullptr),
    timeIndex_(vf.cref().timeIndex())
{
}

// * * * * * * * * * * * * * Destructor  * * * * * * * * * * * //

// Destructor of the class (clear memory)
template <class Type, template<class> class PatchField, class GeoMesh>
Foam::deviceGeometricField<Type, PatchField, GeoMesh>::~deviceGeometricField()
{
    if (field0Ptr_)
        delete field0Ptr_;

    if (fieldPrevIterPtr_)
        delete fieldPrevIterPtr_;
}

// * * * * * * * * * * * * * Public Member Functions  * * * * * * * * * * * //

template <class Type, template<class> class PatchField, class GeoMesh>
inline Foam::tmp<Foam::deviceGeometricField<Type, PatchField, GeoMesh>>
Foam::deviceGeometricField<Type, PatchField, GeoMesh>::clone() const
{
    tmp<Foam::deviceGeometricField<Type, PatchField, GeoMesh>> fld
    (
        new Foam::deviceGeometricField<Type, PatchField, GeoMesh>(*this)
    );
    return fld;
}

template <class Type, template<class> class PatchField, class GeoMesh>
bool Foam::deviceGeometricField<Type, PatchField, GeoMesh>::needReference() const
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

template <class Type, template<class> class PatchField, class GeoMesh>
void Foam::deviceGeometricField<Type, PatchField, GeoMesh>::replace
(
    const label direction,
    const deviceGeometricField<cmptType, PatchField, GeoMesh>& vf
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

template <class Type, template<class> class PatchField, class GeoMesh>
void Foam::deviceGeometricField<Type, PatchField, GeoMesh>::replace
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

template <class Type, template<class> class PatchField, class GeoMesh>
Foam::tmp
<
    Foam::deviceGeometricField
    <
        typename Foam::deviceGeometricField<Type, PatchField, GeoMesh>::cmptType,
        PatchField,
        GeoMesh
    >
>
Foam::deviceGeometricField<Type, PatchField, GeoMesh>::component(const label direction) const
{
    tmp<deviceGeometricField<cmptType, PatchField, GeoMesh>> tvf
    (
        new deviceGeometricField<cmptType, PatchField, GeoMesh>
        (
            this->name(),
            this->mesh()
        )
    );

    deviceGeometricField<cmptType, PatchField, GeoMesh>& vf = tvf.ref();
    vf.internalField() = this->internalField_.component(direction);
    for (label patchi = 0; patchi < this->boundaryField_.numPatches(); ++patchi)
    {
        vf.boundaryField()[patchi] = this->boundaryField_[patchi].component(direction);
    }

    return tvf;
}

template<class Type, template<class> class PatchField, class GeoMesh>
void Foam::deviceGeometricField<Type, PatchField, GeoMesh>::relax(const scalar alpha)
{
    // DebugInFunction
    //    << "Relaxing" << nl << this->info() << " by " << alpha << endl;

    const deviceGeometricField<Type, PatchField, GeoMesh>& prIter = prevIter();
    *this = prIter + (*this - prIter) * alpha;
}

template<class Type, template<class> class PatchField, class GeoMesh>
void Foam::deviceGeometricField<Type, PatchField, GeoMesh>::relax()
{
    word name = this->name();

#if OPENFOAM >= 2312
    if (this->geometricField().mesh().data().isFinalIteration())
    {
        name += "Final";
    }
#else
    if
    (
        this->geometricField().mesh().data::template getOrDefault<bool>
        (
            "finalIteration",
            false
        )
    )
    {
        name += "Final";
    }
#endif

    scalar relaxCoeff = 1;

#if OPENFOAM >= 2312
    if (this->geometricField().mesh().relaxField(name, relaxCoeff))
    {
        relax(relaxCoeff);
    }
#else
    if (this->geometricField().mesh().relaxField(name))
    {
        relax(this->geometricField().mesh().fieldRelaxationFactor(name));
    }
#endif
}

// Copies data in memory pool from OpenFOAM geometric volume field
template <class Type, template<class> class PatchField, class GeoMesh>
void Foam::deviceGeometricField<Type, PatchField, GeoMesh>::copyIn
(
    const GeometricField<Type, PatchField, GeoMesh>& fld
)
{
    this->internalField_.copyIn(fld.cdata());
    this->boundaryField_.copyIn(fld.boundaryField());
}

// Copies data in memory pool from array
template <class Type, template<class> class PatchField, class GeoMesh>
void Foam::deviceGeometricField<Type, PatchField, GeoMesh>::copyIn(const Type* const fld)
{
    this->internalField_.copyIn(fld);
    this->boundaryField_.copyIn(fld + GeoMesh::size(this->mesh_.openFoamMesh()));
}

// Copies data from memory pool to OpenFOAM geometric volume field
template <class Type, template<class> class PatchField, class GeoMesh>
void Foam::deviceGeometricField<Type, PatchField, GeoMesh>::copyOut
(
    GeometricField<Type, PatchField, GeoMesh>& fld
)
{
    this->internalField_.copyOut(fld.data());
    this->boundaryField_.copyOut(fld.boundaryFieldRef(false));
}

// Copies data from memory pool to array
template <class Type, template<class> class PatchField, class GeoMesh>
void Foam::deviceGeometricField<Type, PatchField, GeoMesh>::copyOut(Type* const fld)
{
    this->internalField_.copyOut(fld);
    this->boundaryField_.copyOut(fld + GeoMesh::size(this->mesh_.openFoamMesh()));
}

//- Store the old-time field
template <class Type, template<class> class PatchField, class GeoMesh>
void Foam::deviceGeometricField<Type, PatchField, GeoMesh>::storeOldTimes() const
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
template <class Type, template<class> class PatchField, class GeoMesh>
void Foam::deviceGeometricField<Type, PatchField, GeoMesh>::storeOldTime() const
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
template <class Type, template<class> class PatchField, class GeoMesh>
const Foam::deviceGeometricField<Type, PatchField, GeoMesh>&
Foam::deviceGeometricField<Type, PatchField, GeoMesh>::oldTime() const
{
    if (!field0Ptr_)
    {
        if (geometricField_)
        {
            field0Ptr_ = new deviceGeometricField<Type, PatchField, GeoMesh>
            (
                this->name_ + "_0",
                this->mesh_,
                this->geometricField_->oldTime()
            );
        }
        else
        {
            field0Ptr_ = new deviceGeometricField<Type, PatchField, GeoMesh>
            (
                this->name_ + "_0",
                this->mesh_,
                Foam::Zero
            );
        }
        
        if(!this->name().ends_with("_0"))
        {
            this->timeIndex_ = this->mesh().openFoamMesh().time().timeIndex();
        }
    }
    else
    {
        storeOldTimes();
    }

    return *field0Ptr_;
}

template <class Type, template<class> class PatchField, class GeoMesh>
Foam::deviceGeometricField<Type, PatchField, GeoMesh>&
Foam::deviceGeometricField<Type, PatchField, GeoMesh>::oldTime()
{
    static_cast<const deviceGeometricField<Type, PatchField, GeoMesh>&>(*this)
        .oldTime();

    return *field0Ptr_;
}

template<class Type, template<class> class PatchField, class GeoMesh>
void Foam::deviceGeometricField<Type, PatchField, GeoMesh>::storePrevIter()
{
    if (!fieldPrevIterPtr_)
    {
        /* DebugInFunction
            << "Allocating previous iteration field" << nl
            << this->info() << endl; */

        fieldPrevIterPtr_ = new deviceGeometricField<Type, PatchField, GeoMesh>
        (
            this->name() + "PrevIter",
            this->mesh(),
            this->geometricField()
        );
    }
    else
    {
        *fieldPrevIterPtr_ = *this;
    }
}

template<class Type, template<class> class PatchField, class GeoMesh>
const Foam::deviceGeometricField<Type, PatchField, GeoMesh>&
Foam::deviceGeometricField<Type, PatchField, GeoMesh>::prevIter() const
{
    if (!fieldPrevIterPtr_)
    {
        Info << " prevIter no data " << nl;
        FatalErrorInFunction
            << "previous iteration field" << endl /*<< this->info()*/ << endl
            << "  not stored."
            << "  Use field.storePrevIter() at start of iteration."
            << abort(FatalError);
    }

    return *fieldPrevIterPtr_;
}

template <class Type, template<class> class PatchField, class GeoMesh>
void Foam::deviceGeometricField<Type, PatchField, GeoMesh>::correctBoundaryConditions()
{
    // this->setUpToDate();
    storeOldTimes();
    boundaryField_.evaluate();
}

template <class Type, template<class> class PatchField, class GeoMesh>
void Foam::deviceGeometricField<Type, PatchField, GeoMesh>::setRefValue(label refCell, scalar refValue)
{
    NotImplemented;
    return;
}

// Reset to zero the field and the boundary patches
template <class Type, template<class> class PatchField, class GeoMesh>
void Foam::deviceGeometricField<Type, PatchField, GeoMesh>::reset()
{
    NotImplemented;
    return;
}

template <class Type, template<class> class PatchField, class GeoMesh>
Foam::deviceGeometricField<Type, PatchField, GeoMesh>&
Foam::deviceGeometricField<Type, PatchField, GeoMesh>::reciprocal()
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

template <class Type, template<class> class PatchField, class GeoMesh>
void Foam::deviceGeometricField<Type, PatchField, GeoMesh>::negate()
{
    internalField().negate();
    boundaryField().negate();
}

template <class Type, template<class> class PatchField, class GeoMesh>
void Foam::deviceGeometricField<Type, PatchField, GeoMesh>::operator=
(
    const Foam::deviceGeometricField<Type, PatchField, GeoMesh>& vf
)
{
    this->internalField_ = vf.internalField();
    label numPatches = this->boundaryField_.numPatches();
    for (label patchi=0; patchi<numPatches; ++patchi)
    {
        if (std::is_same<PatchField<Type>, fvsPatchField<Type>>::value &&
            this->boundaryField_[patchi].type() == "symmetry")
        {
            // Avoid calling "evaluate" function for symmetry patches of surface fields - UGLY
            deviceField<Type>& fld = *dynamic_cast<deviceField<Type>*>(&(this->boundaryField_[patchi]));
            fld = vf.boundaryField()[patchi];
        }
        else
        {
            this->boundaryField_[patchi] = vf.boundaryField()[patchi];
        }
    }
}

template <class Type, template<class> class PatchField, class GeoMesh>
void Foam::deviceGeometricField<Type, PatchField, GeoMesh>::operator+=
(
    const Foam::deviceGeometricField<Type, PatchField, GeoMesh>& vf
)
{
    this->internalField_ += vf.internalField();
    label numPatches = this->boundaryField_.numPatches();
    for (label patchi=0; patchi<numPatches; ++patchi)
    {
        this->boundaryField_[patchi] += vf.boundaryField()[patchi];
    }
}

template <class Type, template<class> class PatchField, class GeoMesh>
void Foam::deviceGeometricField<Type, PatchField, GeoMesh>::operator+=
(
    const scalar& vf
)
{
    this->internalField_ += vf;
    label numPatches = this->boundaryField_.numPatches();
    for (label patchi=0; patchi<numPatches; ++patchi)
    {
        this->boundaryField_[patchi] += vf;
    }
}
template <class Type, template<class> class PatchField, class GeoMesh>
void Foam::deviceGeometricField<Type, PatchField, GeoMesh>::operator-=
(
    const Foam::deviceGeometricField<Type, PatchField, GeoMesh>& vf
)
{
    this->internalField_ -= vf.internalField();
    label numPatches = this->boundaryField_.numPatches();
    for (label patchi=0; patchi<numPatches; ++patchi)
    {
        this->boundaryField_[patchi] -= vf.boundaryField()[patchi];
    }
}

template <class Type, template<class> class PatchField, class GeoMesh>
void Foam::deviceGeometricField<Type, PatchField, GeoMesh>::operator*=
(
    const Foam::deviceGeometricField<scalar, PatchField, GeoMesh>& vf
)
{
    this->internalField_ *= vf.internalField();
    label numPatches = this->boundaryField_.numPatches();
    for (label patchi=0; patchi<numPatches; ++patchi)
    {
        this->boundaryField_[patchi] *= vf.boundaryField()[patchi];
    }
}

template <class Type, template<class> class PatchField, class GeoMesh>
void Foam::deviceGeometricField<Type, PatchField, GeoMesh>::operator*=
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

template <class Type, template<class> class PatchField, class GeoMesh>
void Foam::deviceGeometricField<Type, PatchField, GeoMesh>::operator/=(const deviceField<scalar>& fld)
{
    this->internalField_ /= fld;
}

template <class Type, template<class> class PatchField, class GeoMesh>
void Foam::deviceGeometricField<Type, PatchField, GeoMesh>::operator/=(const deviceGeometricField<scalar,PatchField,GeoMesh>& vf)
{
    this->internalField_ /= vf.internalField();
    label numPatches = this->boundaryField_.numPatches();
    for (label patchi=0; patchi<numPatches; ++patchi)
    {
        this->boundaryField_[patchi] /= vf.boundaryField()[patchi];
    }
}
// * * * * * * * * * * * * * * * Global Operators  * * * * * * * * * * * * * //

template <class Type, template<class> class PatchField, class GeoMesh>
Foam::tmp<Foam::deviceGeometricField<Type, PatchField, GeoMesh>> Foam::operator-
(
    const tmp<deviceGeometricField<Type, PatchField, GeoMesh>>& tA
)
{
    tmp<deviceGeometricField<Type, PatchField, GeoMesh>> tC(tA.ptr());

    tC.ref().internalField().negate();
    label numPatches = tC.ref().boundaryField().numPatches();
    for (label patchi=0; patchi<numPatches; ++patchi)
    {
        tC.ref().boundaryField()[patchi].negate();
    }

    return tC;
}

template <class Type, template<class> class PatchField, class GeoMesh>
Foam::tmp<Foam::deviceGeometricField<Type, PatchField, GeoMesh>> Foam::operator+
(
    const deviceGeometricField<Type, PatchField, GeoMesh>& tA,
    const deviceGeometricField<Type, PatchField, GeoMesh>& tB
)
{
    tmp<deviceGeometricField<Type, PatchField, GeoMesh>> tC = tA.clone();
    tC.ref() += tB;
    return tC;
}

template <class Type, template<class> class PatchField, class GeoMesh>
Foam::tmp<Foam::deviceGeometricField<Type, PatchField, GeoMesh>> Foam::operator+
(
    const deviceGeometricField<Type, PatchField, GeoMesh>& tA,
    const tmp<deviceGeometricField<Type, PatchField, GeoMesh>>& tB
)
{
    tmp<deviceGeometricField<Type, PatchField, GeoMesh>> tC = tA.clone();
    tC.ref() += tB.ref();
    return tC;
}

template <class Type, template<class> class PatchField, class GeoMesh>
Foam::tmp<Foam::deviceGeometricField<Type, PatchField, GeoMesh>> Foam::operator+
(
    const tmp<deviceGeometricField<Type, PatchField, GeoMesh>>& tA,
    const tmp<deviceGeometricField<Type, PatchField, GeoMesh>>& tB
)
{
    tmp<deviceGeometricField<Type, PatchField, GeoMesh>> tC = tA().clone();
    tC.ref() += tB();
    return tC;
}

template <class Type, template<class> class PatchField, class GeoMesh>
Foam::tmp<Foam::deviceGeometricField<Type, PatchField, GeoMesh>> Foam::operator+
(
    const tmp<deviceGeometricField<Type, PatchField, GeoMesh>>& tA,
    const scalar& tB
)
{
    tmp<deviceGeometricField<Type, PatchField, GeoMesh>> tC(tA().clone());
    tC.ref() += tB;
    return tC;
}

template <class Type, template<class> class PatchField, class GeoMesh>
Foam::tmp<Foam::deviceGeometricField<Type, PatchField, GeoMesh>> Foam::operator-
(
    const deviceGeometricField<Type, PatchField, GeoMesh>& tA,
    const deviceGeometricField<Type, PatchField, GeoMesh>& tB
)
{
    tmp<deviceGeometricField<Type, PatchField, GeoMesh>> tC = tA.clone();
    tC.ref() -= tB;
    return tC;
}

template <class Type, template<class> class PatchField, class GeoMesh>
Foam::tmp<Foam::deviceGeometricField<Type, PatchField, GeoMesh>> Foam::operator-
(
    const deviceGeometricField<Type, PatchField, GeoMesh>& tA,
    const tmp<deviceGeometricField<Type, PatchField, GeoMesh>>& tB
)
{
    tmp<deviceGeometricField<Type, PatchField, GeoMesh>> tC = tA.clone();
    tC.ref() -= tB.ref();
    return tC;
}

template <class Type, template<class> class PatchField, class GeoMesh>
Foam::tmp<Foam::deviceGeometricField<Type, PatchField, GeoMesh>> Foam::operator-
(
    const tmp<deviceGeometricField<Type, PatchField, GeoMesh>>& tA,
    const tmp<deviceGeometricField<Type, PatchField, GeoMesh>>& tB
)
{
    tmp<deviceGeometricField<Type, PatchField, GeoMesh>> tC = tA().clone();
    tC.ref() -= tB();
    return tC;
}

template <class Type, template<class> class PatchField, class GeoMesh>
Foam::tmp<Foam::deviceGeometricField<Type, PatchField, GeoMesh>> Foam::operator*
(
    const deviceGeometricField<Type, PatchField, GeoMesh>& tA,
    const scalar& tB
)
{
    tmp<deviceGeometricField<Type, PatchField, GeoMesh>> tC = tA.clone();
    tC.ref() *= tB;
    return tC;
}

template <class Type, template<class> class PatchField, class GeoMesh>
Foam::tmp<Foam::deviceGeometricField<Type, PatchField, GeoMesh>> Foam::operator*
(
    const scalar& tB,
    const deviceGeometricField<Type, PatchField, GeoMesh>& tA
)
{
    tmp<deviceGeometricField<Type, PatchField, GeoMesh>> tC = tA.clone();
    tC.ref() *= tB;
    return tC;
}

template <class Type, template<class> class PatchField, class GeoMesh>
Foam::tmp<Foam::deviceGeometricField<Type, PatchField, GeoMesh>> Foam::operator*
(
    const tmp<deviceGeometricField<Type, PatchField, GeoMesh>>& tA,
    const scalar& tB
)
{
    tmp<deviceGeometricField<Type, PatchField, GeoMesh>> tC(tA().clone());
    tC.ref() *= tB;
    return tC;
}

template <class Type, template<class> class PatchField, class GeoMesh>
Foam::tmp<Foam::deviceGeometricField<Type, PatchField, GeoMesh>> Foam::operator*
(
    const scalar& tB,
    const tmp<deviceGeometricField<Type, PatchField, GeoMesh>>& tA
)
{
    tmp<deviceGeometricField<Type, PatchField, GeoMesh>> tC(tA().clone());
    tC.ref() *= tB;
    return tC;
}

template <class Type, template<class> class PatchField, class GeoMesh>
Foam::tmp<Foam::deviceGeometricField<Type, PatchField, GeoMesh>> Foam::operator*
(
    const deviceGeometricField<Type, PatchField, GeoMesh>& tA,
    const deviceGeometricField<scalar, PatchField, GeoMesh>& tB
)
{
    tmp<deviceGeometricField<Type, PatchField, GeoMesh>> tC = tA.clone();
    tC.ref() *= tB;
    return tC;
}

template <class Type, template<class> class PatchField, class GeoMesh>
Foam::tmp<Foam::deviceGeometricField<Type, PatchField, GeoMesh>> Foam::operator*
(
    const deviceGeometricField<scalar, PatchField, GeoMesh>& tA,
    const tmp<deviceGeometricField<Type, PatchField, GeoMesh>>& tB
)
{
    tmp<deviceGeometricField<Type, PatchField, GeoMesh>> tC = tB.ref().clone();
    tC.ref() *= tA;
    return tC;
}

template <class Type, template<class> class PatchField, class GeoMesh>
Foam::tmp<Foam::deviceGeometricField<Type, PatchField, GeoMesh>> Foam::operator*
(
    const tmp<deviceGeometricField<Type, PatchField, GeoMesh>>& tB,
    const deviceGeometricField<scalar, PatchField, GeoMesh>& tA
)
{
    tmp<deviceGeometricField<Type, PatchField, GeoMesh>> tC = tB.ref().clone();
    tC.ref() *= tA;
    return tC;
}

template <class Type, template<class> class PatchField, class GeoMesh>
Foam::tmp<Foam::deviceGeometricField<Type, PatchField, GeoMesh>> Foam::operator/
(
    const tmp<deviceGeometricField<Type, PatchField, GeoMesh>>& tB,
    const deviceGeometricField<scalar, PatchField, GeoMesh>& tA // TODO
)
{
    tmp<deviceGeometricField<Type, PatchField, GeoMesh>> tC = tB.ref().clone();
    tC.ref() /= tA;
    return tC;
}

template <class Type, template<class> class PatchField, class GeoMesh>
Foam::tmp<Foam::deviceGeometricField<Type, PatchField, GeoMesh>> Foam::operator/
(
    const tmp<deviceGeometricField<Type, PatchField, GeoMesh>>& tB,
    const tmp<deviceGeometricField<scalar, PatchField, GeoMesh>>& tA // TODO
)
{
    tmp<deviceGeometricField<Type, PatchField, GeoMesh>> tC = tB.ref().clone();
    tC.ref() /= tA();
    return tC;
}
template <class Type, template<class> class PatchField, class GeoMesh>
Foam::tmp<Foam::deviceGeometricField<Type, PatchField, GeoMesh>> Foam::operator*
(
    const tmp<deviceGeometricField<Type, PatchField, GeoMesh>>& tA,
    const tmp<deviceGeometricField<scalar, PatchField, GeoMesh>>& tB
)
{
    tmp<deviceGeometricField<Type, PatchField, GeoMesh>> tC(tA().clone());
    tC.ref() *= tB();
    return tC;
}

template <template<class> class PatchField, class GeoMesh>
Foam::tmp<Foam::deviceGeometricField<Foam::scalar, PatchField, GeoMesh>> Foam::operator&
(
    const Foam::tmp<Foam::deviceGeometricField<Foam::vector, PatchField, GeoMesh>>& tA,
    const Foam::tmp<Foam::deviceGeometricField<Foam::vector, PatchField, GeoMesh>>& tB
)
{
    auto tC = tmp<deviceGeometricField<scalar, PatchField, GeoMesh>>::New("tC",tA().mesh(),0.0);
    tC.ref().internalField() = tA().internalField() & tB().internalField();
    label numPatches = tA().boundaryField().numPatches();
    for (label patchi=0; patchi<numPatches; ++patchi)
    {
        tC.ref().boundaryField()[patchi] = tA().boundaryField()[patchi] & tB().boundaryField()[patchi];
    }
    return tC;
}
// * * * * * * * * * * * * * Private Member Functions  * * * * * * * * * * * //

// * * * * * * * * * * * * * Non-member functions  * * * * * * * * * * * //

//#include "deviceGeometricFieldFunctions.C"
// * * * * * * * * * * * * * Explicit instantiations  * * * * * * * * * * * //

#define maketmpVolumeFieldUnaryGlobalOperator(TypeA, PatchField, GeoMesh, Op)                       \
    template Foam::tmp<Foam::deviceGeometricField<TypeA, PatchField, GeoMesh>> Foam::operator Op (  \
        const tmp<Foam::deviceGeometricField<TypeA, PatchField, GeoMesh>>& tA                       \
    );

#define makeVolumeFieldGlobalOperator(TypeA, TypeB, PatchField, GeoMesh, Op)                       \
    template Foam::tmp<Foam::deviceGeometricField<TypeA, PatchField, GeoMesh>> Foam::operator Op ( \
        const Foam::deviceGeometricField<TypeA, PatchField, GeoMesh>& tA,                          \
        const Foam::deviceGeometricField<TypeB, PatchField, GeoMesh>& tB                           \
    );

#define maketmpVolumeFieldGlobalOperator(TypeA, TypeB, PatchField, GeoMesh, Op)                     \
    template Foam::tmp<Foam::deviceGeometricField<TypeB, PatchField, GeoMesh>> Foam::operator Op (  \
        const Foam::deviceGeometricField<TypeA, PatchField, GeoMesh>& tA,                           \
        const tmp<Foam::deviceGeometricField<TypeB, PatchField, GeoMesh>>& tB                       \
    );

#define maketmpVolumeFieldGlobalOperator2(TypeA, TypeB, PatchField, GeoMesh, Op)                     \
    template Foam::tmp<Foam::deviceGeometricField<TypeB, PatchField, GeoMesh>> Foam::operator Op (  \
        const tmp<Foam::deviceGeometricField<TypeB, PatchField, GeoMesh>>& tB,                       \
        const Foam::deviceGeometricField<TypeA, PatchField, GeoMesh>& tA                           \
    );

#define maketmptmpVolumeFieldGlobalOperator(TypeA, TypeB, PatchField, GeoMesh, Op)                 \
    template Foam::tmp<Foam::deviceGeometricField<TypeB, PatchField, GeoMesh>> Foam::operator Op ( \
        const Foam::tmp<Foam::deviceGeometricField<TypeA, PatchField, GeoMesh>>& tA,               \
        const Foam::tmp<Foam::deviceGeometricField<TypeB, PatchField, GeoMesh>>& tB                \
    );

#define maketmptmpVolumeFieldGlobalOperator2(TypeA, TypeB, PatchField, GeoMesh, Op)                 \
    template Foam::tmp<Foam::deviceGeometricField<TypeA, PatchField, GeoMesh>> Foam::operator Op ( \
        const Foam::tmp<Foam::deviceGeometricField<TypeA, PatchField, GeoMesh>>& tA,               \
        const Foam::tmp<Foam::deviceGeometricField<TypeB, PatchField, GeoMesh>>& tB                \
    );

#define makeVolumeFieldCmptGlobalOperator(TypeA, TypeB, PatchField, GeoMesh, Op)                   \
    template Foam::tmp<Foam::deviceGeometricField<TypeA, PatchField, GeoMesh>> Foam::operator Op ( \
        const Foam::deviceGeometricField<TypeA, PatchField, GeoMesh>& tA,                          \
        const TypeB& tB                                                                            \
    );

#define makeVolumeFieldCmptGlobalOperator2(TypeA, TypeB, PatchField, GeoMesh, Op)                   \
    template Foam::tmp<Foam::deviceGeometricField<TypeA, PatchField, GeoMesh>> Foam::operator Op ( \
        const TypeB& tB,                                                                            \
        const Foam::deviceGeometricField<TypeA, PatchField, GeoMesh>& tA                          \
    );

#define maketmpVolumeFieldCmptGlobalOperator(TypeA, TypeB, PatchField, GeoMesh, Op)                \
    template Foam::tmp<Foam::deviceGeometricField<TypeA, PatchField, GeoMesh>> Foam::operator Op ( \
        const Foam::tmp<Foam::deviceGeometricField<TypeA, PatchField, GeoMesh>>& tA,               \
        const TypeB& tB                                                                            \
    );

#define maketmpVolumeFieldCmptGlobalOperator2(TypeA, TypeB, PatchField, GeoMesh, Op)                \
    template Foam::tmp<Foam::deviceGeometricField<TypeA, PatchField, GeoMesh>> Foam::operator Op ( \
        const TypeB& tB,                                                                           \
        const Foam::tmp<Foam::deviceGeometricField<TypeA, PatchField, GeoMesh>>& tA                \
    );

#define maketmptmpVolumeFieldGlobalOperatorInner(PatchField, GeoMesh, Op)                     \
                template Foam::tmp<Foam::deviceGeometricField<Foam::scalar, PatchField, GeoMesh>> Foam::operator Op (  \
        const tmp<Foam::deviceGeometricField<Foam::vector, PatchField, GeoMesh>>& tA,                           \
        const tmp<Foam::deviceGeometricField<Foam::vector, PatchField, GeoMesh>>& tB                       \
    );

#define makeVolumeFieldGlobalOperators(Type, PatchField, GeoMesh)                     \
    makeVolumeFieldGlobalOperator(Type, Type, PatchField, GeoMesh, +)                 \
    maketmpVolumeFieldGlobalOperator(Type, Type, PatchField, GeoMesh, +)              \
    maketmptmpVolumeFieldGlobalOperator(Type, Type, PatchField, GeoMesh, +)           \
    maketmptmpVolumeFieldGlobalOperator(Type, Type, PatchField, GeoMesh, -)           \
    makeVolumeFieldGlobalOperator(Type, Type, PatchField, GeoMesh, -)                 \
    maketmpVolumeFieldGlobalOperator(Type, Type, PatchField, GeoMesh, -)              \
    maketmpVolumeFieldGlobalOperator2(Foam::scalar, Type, PatchField, GeoMesh, *)              \
    maketmpVolumeFieldUnaryGlobalOperator(Type, PatchField, GeoMesh, -)               \
    makeVolumeFieldCmptGlobalOperator(Type, Foam::scalar, PatchField, GeoMesh, *)     \
    makeVolumeFieldCmptGlobalOperator2(Type, Foam::scalar, PatchField, GeoMesh, *)     \
    maketmpVolumeFieldCmptGlobalOperator(Type, Foam::scalar, PatchField, GeoMesh, *)  \
    maketmpVolumeFieldCmptGlobalOperator(Type, Foam::scalar, PatchField, GeoMesh, +)  \
    maketmpVolumeFieldCmptGlobalOperator2(Type, Foam::scalar, PatchField, GeoMesh, *)  \
    makeVolumeFieldGlobalOperator(Type, Foam::scalar, PatchField, GeoMesh, *)         \
    maketmpVolumeFieldGlobalOperator(Foam::scalar, Type, PatchField, GeoMesh, *)      \
    maketmpVolumeFieldGlobalOperator2(Foam::scalar, Type, PatchField, GeoMesh, /)      \
    maketmptmpVolumeFieldGlobalOperator2(Type, Foam::scalar, PatchField, GeoMesh, *)   \
    maketmptmpVolumeFieldGlobalOperator2(Type, Foam::scalar, PatchField, GeoMesh, /)

#define makeVolumeField(Type, PatchField, GeoMesh)                                 \
    template class Foam::deviceGeometricField<Type, PatchField, GeoMesh>;          \
    makeVolumeFieldGlobalOperators(Type, PatchField, GeoMesh)

makeVolumeField(Foam::scalar, Foam::fvPatchField, Foam::volMesh)
makeVolumeField(Foam::vector, Foam::fvPatchField, Foam::volMesh)
makeVolumeField(Foam::tensor, Foam::fvPatchField, Foam::volMesh)

makeVolumeField(Foam::scalar, Foam::fvsPatchField, Foam::surfaceMesh)
makeVolumeField(Foam::vector, Foam::fvsPatchField, Foam::surfaceMesh)
makeVolumeField(Foam::tensor, Foam::fvsPatchField, Foam::surfaceMesh)

maketmptmpVolumeFieldGlobalOperatorInner(Foam::fvPatchField, Foam::volMesh, &)
maketmptmpVolumeFieldGlobalOperatorInner(Foam::fvsPatchField, Foam::surfaceMesh, &)
// ************************************************************************* //

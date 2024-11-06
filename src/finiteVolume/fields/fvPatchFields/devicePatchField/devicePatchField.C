/*---------------------------------------------------------------------------*\
-------------------------------------------------------------------------------
    Copyright (C) 2023-2024 CINECA
    Copyright (C) 2011-2016 OpenFOAM Foundation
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
#include "devicePatchField.H"
#include "deviceFixedValuePatchField.H"
#include "deviceZeroGradientPatchField.H"
#include "deviceNoSlipPatchField.H"
#include "deviceSlipPatchField.H"
#include "deviceEmptyPatchField.H"
#include "deviceCalculatedPatchField.H"
#include "deviceProcessorPatchField.H"
#include "deviceMixedPatchField.H"
#include "deviceInletOutletPatchField.H"
#include "deviceFixedMeanPatchField.H"
#include "devicenutUSpaldingWallFunctionFvPatchScalarField.H"
#include "deviceOmegaWallFunctionPatchField.H"
#include "deviceSymmetryPatchField.H"
#include "tmp.H"
#include "cellList.H"
#include "fileOperation.H"

#ifdef have_cuda
template<typename T>Foam::devicePatchFieldExecutor Foam::devicePatchField<T>::exec_ = cudaPatchFieldExecutor();
#else
template<typename T>Foam::devicePatchFieldExecutor Foam::devicePatchField<T>::exec_ = cpuPatchFieldExecutor();
#endif

// * * * * * * * * * * * * * * * Constructors  * * * * * * * * * * * * * * * //

// Construct a specific field boundary definition by explicitly passing all the needed data.
template <typename T>
Foam::devicePatchField<T>::devicePatchField
(
    const devicePatch&    patch,
    const deviceField<T>& internalField,
    const deviceMesh& mesh,
    const word&           type,
    const T* srcData
):
    deviceField<T>(patch.size(), srcData),
    patch_(const_cast<devicePatch*>(&patch)),
    updated_(false),
    manipulatedMatrix_(false),
    internalField_(internalField),
    mesh_(mesh),
    type_(type),
    nComp_(sizeof(T)/sizeof(scalar)),
    faceCells_(nullptr),
    cellFaces_(nullptr),
    cellFacesStart_(nullptr),
    faceColoring_(nullptr)

{}

// Initialize a field boundary patch. This constructor assumes that the boundary condition does not need internal states.
template <typename T>
Foam::devicePatchField<T>::devicePatchField
(
        const devicePatch&    patch,
        const deviceField<T>& internalField,
        const deviceMesh& mesh,
        const word&           type,
        const  T               value
):
    deviceField<T>(patch.size(), value),
    patch_(const_cast<devicePatch*>(&patch)),
    updated_(false),
    manipulatedMatrix_(false),
    internalField_(internalField),
    mesh_(mesh),
    type_(type),
    nComp_(sizeof(T)/sizeof(scalar)),
    faceCells_(nullptr),
    cellFaces_(nullptr),
    cellFacesStart_(nullptr),
    faceColoring_(nullptr)
{}

// Field boundary patch copy constructor
template <typename T>
Foam::devicePatchField<T>::devicePatchField
(
    const devicePatchField<T>& patchField
):
    deviceField<T>(patchField),
    patch_(patchField.patch_),
    updated_(false),
    manipulatedMatrix_(false),
    internalField_(patchField.internalField()),
    mesh_(patchField.mesh_),
    type_(patchField.type_),
    nComp_(patchField.nComp_),
    faceCells_(patchField.faceCells_),
    cellFaces_(patchField.cellFaces_),
    cellFacesStart_(patchField.cellFacesStart_),
    faceColoring_(patchField.faceColoring_)
{}

// Generic patch field constructor
#define newtmpPatchField(patchType, source, Type) \
    tmp<devicePatchField<Type>> tmpfield          \
        (                                         \
            new patchType<Type>                   \
            (                                     \
                patch,                            \
                internalField,                    \
                mesh,                             \
                patchFieldType,                   \
                source                            \
            )                                     \
        );                                        \
    return tmpfield;

#define newtmpPatchScalarField(patchType, source)       \
    tmp<devicePatchField<scalar>> tmpfield              \
        (                                               \
            new patchType                               \
            (                                           \
                patch,                                  \
                internalField,                          \
                mesh,                                   \
                patchFieldType,                         \
                source                                  \
            )                                           \
        );                                              \
    return tmpfield;

#define newtmpPatchScalarField2(patchType, dict, source)  \
    tmp<devicePatchField<scalar>> tmpfield                \
        (                                                 \
            new patchType                                 \
            (                                             \
                patch,                                    \
                internalField,                            \
                mesh,                                     \
                patchFieldType,                           \
                dict,                                     \
                source                                    \
            )                                             \
        );                                                \
    return tmpfield;

#define newtmpPatchFields(source, T)                              \
    if                                                            \
    (                                                             \
        patchFieldType == "symmetry" ||                           \
        patch.type() == "symmetry"                                \
    )                                                             \
    {                                                             \
        tmp<devicePatchField<T>> tmpfield                         \
        (                                                         \
            new deviceSymmetryPatchField<T>                       \
            (                                                     \
                patch,                                            \
                internalField,                                    \
                mesh,                                             \
                "symmetry",                                       \
                source                                            \
            )                                                     \
        );                                                        \
        return tmpfield;                                          \
    }                                                             \
    else if                                                       \
    (                                                             \
        patchFieldType == "fixedValue" ||                         \
        patchFieldType == "codedFixedValue"                       \
    )                                                             \
    {                                                             \
        newtmpPatchField(deviceFixedValuePatchField, source, T)   \
    }                                                             \
    else if                                                       \
    (                                                             \
        patchFieldType == "zeroGradient" ||                       \
        patchFieldType == "kqRWallFunction"                       \
    )                                                             \
    {                                                             \
        newtmpPatchField(deviceZeroGradientPatchField, source, T) \
    }                                                             \
    else if (patchFieldType == "empty")                           \
    {                                                             \
        newtmpPatchField(deviceEmptyPatchField, source, T)        \
    }                                                             \
    else if (patchFieldType == "noSlip")                          \
    {                                                             \
        newtmpPatchField(deviceNoSlipPatchField, source, T)       \
    }                                                             \
    else if (patchFieldType == "slip")                            \
    {                                                             \
        newtmpPatchField(deviceSlipPatchField, source, T)         \
    }                                                             \
    else if (patchFieldType == "calculated")                      \
    {                                                             \
        newtmpPatchField(deviceCalculatedPatchField, source, T)   \
    }                                                             \
    else if (patchFieldType == "processor")                       \
    {                                                             \
        newtmpPatchField(deviceProcessorPatchField, source, T)    \
    }                                                             \
    else if (patchFieldType == "mixed")                           \
    {                                                             \
        newtmpPatchField(deviceMixedPatchField, source, T)        \
    }                                                             \
    else if (patchFieldType == "inletOutlet")                     \
    {                                                             \
        newtmpPatchField(deviceInletOutletPatchField, source, T)  \
    }                                                             \
    else if (patchFieldType == "fixedMean")                       \
    {                                                             \
        newtmpPatchField(deviceFixedMeanPatchField, source, T)    \
    }

#define newtmpPatchScalarFields(source)                                                      \
    else if (patchFieldType == "nutUSpaldingWallFunction")                                   \
    {                                                                                        \
        newtmpPatchScalarField(devicenutUSpaldingWallFunctionFvPatchScalarField, source)     \
    }                                                                                        \
    else if (patchFieldType == "omegaWallFunction")                                          \
    {                                                                                        \
        newtmpPatchScalarField(deviceOmegaWallFunctionPatchField, source)                    \
    }

#define newtmpPatchScalarFields2(dict, source)                                                      \
    else if (patchFieldType == "nutUSpaldingWallFunction")                                          \
    {                                                                                               \
        newtmpPatchScalarField2(devicenutUSpaldingWallFunctionFvPatchScalarField, dict, source)     \
    }                                                                                               \
    else if (patchFieldType == "omegaWallFunction")                                                 \
    {                                                                                               \
        newtmpPatchScalarField2(deviceOmegaWallFunctionPatchField, dict, source)                    \
    }

// Static constructor method with data source
template <typename T>
Foam::tmp<Foam::devicePatchField<T>>
Foam::devicePatchField<T>::New
(
    const word& patchFieldType,
    const deviceField<T>& internalField,
    const deviceMesh& mesh,
    const devicePatch& patch,
    const T* srcData
)
{
    newtmpPatchFields(srcData, T)
    else
    {
        FatalErrorInFunction << "ERROR: " << patchFieldType <<
        " boundary condition is not implemented" << abort(FatalError);
        newtmpPatchField(deviceEmptyPatchField, srcData, T)
    }
}

// Static constructor method with data source
template <typename T>
Foam::tmp<Foam::devicePatchField<T>>
Foam::devicePatchField<T>::New
(
    const dictionary& dict,
    const deviceField<T>& internalField,
    const deviceMesh& mesh,
    const devicePatch& patch,
    const T* srcData
)
{
    word patchFieldType = dict.getOrDefault("type", word("none"));
    newtmpPatchFields(srcData, T)
    else
    {
        FatalErrorInFunction << "ERROR: " << patchFieldType <<
        " boundary condition is not implemented" << abort(FatalError);
        newtmpPatchField(deviceEmptyPatchField, srcData, T)
    }
}

// Static constructor method with data source for scalar patches
template <>
Foam::tmp<Foam::devicePatchField<Foam::scalar>>
Foam::devicePatchField<Foam::scalar>::New
(
    const word& patchFieldType,
    const deviceField<scalar>& internalField,
    const deviceMesh& mesh,
    const devicePatch& patch,
    const scalar* srcData
)
{
    newtmpPatchFields(srcData, scalar)
    newtmpPatchScalarFields(srcData)
    else
    {
        FatalErrorInFunction << "ERROR: " << patchFieldType <<
        " boundary condition is not implemented" << abort(FatalError);
        newtmpPatchField(deviceEmptyPatchField, srcData, scalar)
    }
}

// Static constructor method with data source for scalar patches
template <>
Foam::tmp<Foam::devicePatchField<Foam::scalar>>
Foam::devicePatchField<Foam::scalar>::New
(
    const dictionary& dict,
    const deviceField<scalar>& internalField,
    const deviceMesh& mesh,
    const devicePatch& patch,
    const scalar* srcData
)
{
    word patchFieldType = dict.getOrDefault("type", word("none"));
    newtmpPatchFields(srcData, scalar)
    newtmpPatchScalarFields2(dict, srcData)
    else
    {
        FatalErrorInFunction << "ERROR: " << patchFieldType <<
        " boundary condition is not implemented" << abort(FatalError);
        newtmpPatchField(deviceEmptyPatchField, srcData, scalar)
    }
}

// Static constructor method with fixed value
template <typename T>
Foam::tmp<Foam::devicePatchField<T>>
Foam::devicePatchField<T>::New
(
    const word& patchFieldType,
    const deviceField<T>& internalField,
    const deviceMesh& mesh,
    const devicePatch& patch,
    const T value
)
{
    newtmpPatchFields(value, T)
    else
    {
        FatalErrorInFunction << "ERROR: " << patchFieldType <<
        " boundary condition is not implemented" << abort(FatalError);
        newtmpPatchField(deviceEmptyPatchField, value, T)
    }
}

// Static constructor method with fixed value for scalar patches
template <>
Foam::tmp<Foam::devicePatchField<Foam::scalar>>
Foam::devicePatchField<Foam::scalar>::New
(
    const word& patchFieldType,
    const deviceField<scalar>& internalField,
    const deviceMesh& mesh,
    const devicePatch& patch,
    const scalar value
)
{
    newtmpPatchFields(value, scalar)
    newtmpPatchScalarFields(value)
    else
    {
        FatalErrorInFunction << "ERROR: " << patchFieldType <<
        " boundary condition is not implemented" << abort(FatalError);
        newtmpPatchField(deviceEmptyPatchField, value, scalar)
    }
}

// * * * * * * * * * * * * * * * Destructors  * * * * * * * * * * * * * * * //

template <typename T>
Foam::devicePatchField<T>::~devicePatchField()
{
    if(faceCells_)
    {
        delete faceCells_;
    }

    if(cellFaces_)
    {
        delete cellFaces_;
    }

    if(cellFacesStart_)
    {
        delete cellFacesStart_;
    }

    if(faceColoring_)
    {
        delete faceColoring_;
    }
}

// * * * * * * * * * * * *  Public Member Functions * * * * * * * * * * * *  //

//- Return internal field next to patch and store it in pfld
template <typename T>
Foam::tmp<Foam::deviceField<T>> Foam::devicePatchField<T>::patchInternalField() const
{
    tmp<deviceField<T>> tpfld
    (
        new deviceField<T>
        (
            this->patch().size()
        )
    );
    deviceField<T>& pfld = tpfld.ref();
    this->patchInternalField(pfld);
    return tpfld;
}

//- Return internal field next to patch and store it in pfld
template <typename T>
void Foam::devicePatchField<T>::patchInternalField(deviceField<T>& pfld) const
{
    this->patchInternalField(this->internalField_, pfld);
}

//- Update the coefficients associated with the patch field
//  Sets Updated to true
template <typename T>
void Foam::devicePatchField<T>::updateCoeffs()
{
    setUpdated(true);
    return;
}

//- Evaluate the patch field, sets updated() to false
template <typename T>
void Foam::devicePatchField<T>::evaluate
(
     const Pstream::commsTypes commsType
)
{
    if (!updated())
    {
        updateCoeffs();
    }

    setUpdated(false);
    setManipulated(false);
    return;
}

template <typename T>
Foam::tmp<Foam::deviceField<T>> Foam::devicePatchField<T>::snGrad() const
{
    tmp<deviceField<T>> tfld
    (
        new deviceField<T>
        {
            this->patch().size()
        }
    );
    deviceField<T>& fld = tfld.ref();

    std::visit([this, &fld](const auto& exec)
                { exec.template computeGradientOnBoundaryFace<T>(*this, fld); },
                    exec_);

    return tfld;
}

template <typename T>
void Foam::devicePatchField<T>::patchInternalField
(
    const deviceField<T>& internalField,
    deviceField<T>& pfld
) const
{

    std::visit([this, &internalField, &pfld](const auto& exec)
               { exec.template computePatchInternalField<T>(*this, internalField, pfld); },
                 exec_);

    return;
}

template <typename T>
const Foam::deviceField<Foam::label>& Foam::devicePatchField<T>::faceCells() const
{
    if(!faceCells_)
    {
        faceCells_ = new deviceField<label>(size(), &(mesh_.owner().cdata()[begin()]));
    }

    return *faceCells_;
}

template <typename T>
const Foam::deviceField<Foam::label>& Foam::devicePatchField<T>::cellFaces() const
{
    if(!cellFaces_)
    {
        fileName filePath
        (
            mesh_.openFoamMesh().time().path() + "/" +
            mesh_.openFoamMesh().time().constant() + "/" +
            mesh_.openFoamMesh().meshSubDir + "/cellFacesPatch"
        );

        if(fileHandler().isFile(filePath))
        {
            IOList<labelList> cellFacesPatch
            (
                IOobject
                (
                    "cellFacesPatch",
                    mesh_.openFoamMesh().time().findInstance(mesh_.openFoamMesh().meshDir(), "cellFacesPatch"),
                    mesh_.openFoamMesh().meshSubDir,
                    mesh_.openFoamMesh(),
                    IOobject::MUST_READ,
                    IOobject::NO_WRITE
                )
            );
            labelList& cellFaces = cellFacesPatch[patch().index()];
            cellFaces_ = new deviceField<label>(cellFaces.size(), cellFaces.cdata());
        }
        else
        {
            getCellFaces();
        }
    }

    return *cellFaces_;
}

template <typename T>
const Foam::deviceField<Foam::label>& Foam::devicePatchField<T>::cellFacesStart() const
{
    if(!cellFacesStart_)
    {
        fileName filePath
        (
            mesh_.openFoamMesh().time().path() + "/" +
            mesh_.openFoamMesh().time().constant() + "/" +
            mesh_.openFoamMesh().meshSubDir + "/cellFacesStartPatch"
        );

        if(fileHandler().isFile(filePath))
        {
            IOList<labelList> cellFacesStartPatch
            (
                IOobject
                (
                    "cellFacesStartPatch",
                    mesh_.openFoamMesh().time().findInstance(mesh_.openFoamMesh().meshDir(), "cellFacesStartPatch"),
                    mesh_.openFoamMesh().meshSubDir,
                    mesh_.openFoamMesh(),
                    IOobject::MUST_READ,
                    IOobject::NO_WRITE
                )
            );
            labelList& cellFacesStart = cellFacesStartPatch[patch().index()];
            cellFacesStart_ = new deviceField<label>(cellFacesStart.size(), cellFacesStart.cdata());
        }
        else
        {
            getCellFaces();
        }
    }

    return *cellFacesStart_;
}

template <typename T>
const Foam::deviceField<Foam::label>& Foam::devicePatchField<T>::faceColoring() const
{
    if(!faceColoring_)
    {
        fileName filePath
        (
            mesh_.openFoamMesh().time().path() + "/" +
            mesh_.openFoamMesh().time().constant() + "/" +
            mesh_.openFoamMesh().meshSubDir + "/faceColoring"
        );

        if(fileHandler().isFile(filePath))
        {
            IOList<labelList> faceColoring
            (
                IOobject
                (
                    "faceColoring",
                    mesh_.openFoamMesh().time().findInstance(mesh_.openFoamMesh().meshDir(), "faceColoring"),
                    mesh_.openFoamMesh().meshSubDir,
                    mesh_.openFoamMesh(),
                    IOobject::MUST_READ,
                    IOobject::NO_WRITE
                )
            );
            labelList& faceColoringI = faceColoring[patch().index()];
            faceColoring_ = new deviceField<label>(faceColoringI.size(), faceColoringI.cdata());
        }
        else
        {
            getCellFaces();
        };
    }

    return *faceColoring_;
}

// * * * * * * * * * * * * Protected Member Functions  * * * * * * * * * * * * //

template<typename T>
void Foam::devicePatchField<T>::extrapolateInternal()
{
    this->patchInternalField(*this);
    return;
}

template <typename T>
void Foam::devicePatchField<T>::getCellFaces() const
{
    Info << "Computing faceColoring..." << nl;

    const cellList& cells = mesh_.openFoamMesh().cells();
    const labelList& faceCellsFoam = mesh_.openFoamMesh().boundary()[patch_->index()].faceCells();

    const label size = faceCellsFoam.size();

    labelList cellFacesStart(size + 1);

    label totNfaces = 0;
    cellFacesStart[0] = 0;

    for(label i=0; i<size; ++i)
    {
        totNfaces += cells[faceCellsFoam[i]].nFaces();
        cellFacesStart[i+1] = totNfaces;
    }

    if(!cellFacesStart_) cellFacesStart_ = new deviceField<label>(size+1, cellFacesStart.cdata());

    labelList cellFaces(totNfaces, -1);
    labelList faceColoring(totNfaces, -1);

    label faceIterator = 0;
    forAll(faceCellsFoam, i)
    {
        const label celli = faceCellsFoam[i];

        for (const label facei : cells[celli])
        {
            cellFaces[faceIterator] = facei;

            label position = -1;
            for(label j=0; j<faceIterator; ++j)
            {
                if(cellFaces[j] == facei)
                {
                    position = j;
                    break;
                }
            }

            if(position != -1)
            {
                faceColoring[faceIterator] = faceColoring[position];
            }
            else
            {
                faceColoring[faceIterator] = i;
            }

            ++faceIterator;
        }
    }

    if(!cellFaces_) cellFaces_ = new deviceField<label>(totNfaces, cellFaces.cdata());
    if(!faceColoring_) faceColoring_ = new deviceField<label>(totNfaces, faceColoring.cdata());
}

// * * * * * * * * * * * * Private Member Functions  * * * * * * * * * * * * //

// * * * * * * * * * * * * * Non-member functions  * * * * * * * * * * * * * //

// * * * * * * * * * * * * * * * Member Operators  * * * * * * * * * * * * * //

template <typename T>
void Foam::devicePatchField<T>::operator=(const devicePatchField<T>& fld)
{
    deviceField<T>::operator=(fld);
}

template <typename T>
void Foam::devicePatchField<T>::operator=(const tmp<deviceField<T>>& tfld)
{
    deviceField<T>::operator=(tfld);
}

template <typename T>
void Foam::devicePatchField<T>::operator=(const deviceField<T>& fld)
{
    deviceField<T>::operator=(fld);
}

template <typename T>
void Foam::devicePatchField<T>::operator=(const T& value)
{
    deviceField<T>::operator=(value);
}

template<class T>
void Foam::devicePatchField<T>::operator==
(
    const deviceField<T>& tf
)
{
    deviceField<T>::operator=(tf);
}
// * * * * * * * * * * * *  Explicit instantiations * * * * * * * * * * * *  //

template class Foam::devicePatchField<Foam::scalar>;
template class Foam::devicePatchField<Foam::vector>;
template class Foam::devicePatchField<Foam::tensor>;

// ************************************************************************* //

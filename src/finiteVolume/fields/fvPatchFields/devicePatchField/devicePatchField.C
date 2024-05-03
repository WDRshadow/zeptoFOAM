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
#include "devicePatchField.H"
#include "deviceFixedValuePatchField.H"
#include "deviceZeroGradientPatchField.H"
#include "deviceNoSlipPatchField.H"
#include "deviceEmptyPatchField.H"
#include "deviceCalculatedPatchField.H"
#include "deviceProcessorPatchField.H"
#include "deviceMixedPatchField.H"
#include "deviceInletOutletPatchField.H"
#include "deviceFixedMeanPatchField.H"
#include "tmp.H"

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
    internalField_(internalField),
    mesh_(mesh),
    type_(type),
    nComp_(sizeof(T)/sizeof(scalar))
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
    internalField_(internalField),
    mesh_(mesh),
    type_(type),
    nComp_(sizeof(T)/sizeof(scalar))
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
    internalField_(patchField.internalField()),
    mesh_(patchField.mesh_),
    type_(patchField.type_),
    nComp_(patchField.nComp_)
{}

// Generic patch field constructor
#define newtmpPatchField(patchType, source)        \
    tmp<devicePatchField<T>> tmpfield \
        (                                          \
            new patchType<T>          \
            (                                      \
                patch,                             \
                internalField,                     \
                mesh,                              \
                patchFieldType,                    \
                source                             \
            )                                      \
        );                                         \
    return tmpfield;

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
    if (patchFieldType == "fixedValue")
    {
        newtmpPatchField(deviceFixedValuePatchField, srcData)
    }
    else if (patchFieldType == "zeroGradient")
    {
        newtmpPatchField(deviceZeroGradientPatchField, srcData)
    }
    else if (patchFieldType == "empty")
    {
        newtmpPatchField(deviceEmptyPatchField, srcData)
    }
    else if (patchFieldType == "noSlip")
    {
        newtmpPatchField(deviceNoSlipPatchField, srcData)
    }
    else if (patchFieldType == "calculated")
    {
        newtmpPatchField(deviceCalculatedPatchField, srcData)
    }
    else if (patchFieldType == "processor")
    {
        newtmpPatchField(deviceProcessorPatchField, srcData)
    }
    else if (patchFieldType == "mixed")
    {
        newtmpPatchField(deviceMixedPatchField, srcData)
    }
    else if (patchFieldType == "inletOutlet")
    {
        newtmpPatchField(deviceInletOutletPatchField, srcData)
    }
    else if (patchFieldType == "fixedMean")
    {
        newtmpPatchField(deviceFixedMeanPatchField, srcData)
    }
    else
    {
        FatalErrorInFunction << "ERROR: " << patchFieldType <<
        " boundary condition is not implemented" << abort(FatalError);
        newtmpPatchField(deviceEmptyPatchField, srcData)
    }
}

// Static constructor method with fixed value
template <typename T>
Foam::tmp<Foam::devicePatchField<T>>
Foam::devicePatchField<T>::New
(
    const word&           patchFieldType,
    const deviceField<T>& internalField,
    const deviceMesh& mesh,
    const devicePatch&    patch,
    const  T               value
)
{
    if (patchFieldType == "fixedValue")
    {
        newtmpPatchField(deviceFixedValuePatchField, value)
    }
    else if (patchFieldType == "zeroGradient")
    {
        newtmpPatchField(deviceZeroGradientPatchField, value)
    }
    else if (patchFieldType == "empty")
    {
        newtmpPatchField(deviceEmptyPatchField, value)
    }
    else if (patchFieldType == "noSlip")
    {
        newtmpPatchField(deviceNoSlipPatchField, value)
    }
    else if (patchFieldType == "calculated")
    {
        newtmpPatchField(deviceCalculatedPatchField, value)
    }
    else if (patchFieldType == "processor")
    {
        newtmpPatchField(deviceProcessorPatchField, value)
    }
    else if (patchFieldType == "mixed")
    {
        newtmpPatchField(deviceMixedPatchField, value)
    }
    else if (patchFieldType == "inletOutlet")
    {
        newtmpPatchField(deviceInletOutletPatchField, value)
    }
    else if (patchFieldType == "fixedMean")
    {
        newtmpPatchField(deviceFixedMeanPatchField, value)
    }
    else
    {
        FatalErrorInFunction << "ERROR: " << patchFieldType <<
        " boundary condition is not implemented" << abort(FatalError);
        newtmpPatchField(deviceEmptyPatchField, value)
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

// * * * * * * * * * * * * Protected Member Functions  * * * * * * * * * * * * //

template<typename T>
void Foam::devicePatchField<T>::extrapolateInternal()
{
    this->patchInternalField(*this);
    return;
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

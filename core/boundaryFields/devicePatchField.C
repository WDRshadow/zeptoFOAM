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
#include "tmp.H"


// * * * * * * * * * * * * * * * Constructors  * * * * * * * * * * * * * * * //

// Default constructor for the class
template <template<class> class deviceField, typename T>
Foam::devicePatchField<deviceField, T>::devicePatchField():
    patch_(nullptr),
    fieldName_("uninitialized"),
    type_("unknown"),
    nComp_(sizeof(T)/sizeof(scalar)),
    boundaryValues_()
{}

// Construct a specific field boundary definition by explicitly passing all the needed data.
template <template<class> class deviceField, typename T>
Foam::devicePatchField<deviceField, T>::devicePatchField
(
    const devicePatch& patch,
    const word&        fieldName,
    const word&        type,
          T*           srcData
):
    patch_((devicePatch*) &patch),
    fieldName_(fieldName),
    type_(type),
    nComp_(sizeof(T)/sizeof(scalar)),
    boundaryValues_(patch.size(), srcData)
{}

// Initialize a field boundary patch. This constructor assumes that the boundary condition does not need internal states.
template <template<class> class deviceField, typename T>
Foam::devicePatchField<deviceField, T>::devicePatchField
(
        const devicePatch& patch,
        const word&        fieldName,
        const word&        type,
              T            value
):
    patch_((devicePatch*) &patch),
    fieldName_(fieldName),
    type_(type),
    nComp_(sizeof(T)/sizeof(scalar)),
    boundaryValues_(patch.size(), value)
{}

// Field boundary patch copy constructor
template <template<class> class deviceField, typename T>
Foam::devicePatchField<deviceField, T>::devicePatchField
(
    const devicePatchField<deviceField, T>& patchField
):
    patch_(patchField.patch_),
    fieldName_(patchField.fieldName_),
    type_(patchField.type_),
    nComp_(patchField.nComp_),
    boundaryValues_(patchField.boundaryValues_)
{}

// Generic patch field constructor
#define newtmpPatchField(patchType, source)        \
    tmp<devicePatchField<deviceField, T>> tmpfield \
        (                                          \
            new patchType<deviceField, T>          \
            (                                      \
                patch,                             \
                fieldName,                         \
                patchFieldType,                    \
                source                             \
            )                                      \
        );                                         \
    return tmpfield;

// Static constructor method with data source
template <template<class> class deviceField, typename T>
Foam::tmp<Foam::devicePatchField<deviceField,T>>
Foam::devicePatchField<deviceField, T>::New
(
    const word& patchFieldType,
    const word& fieldName,
    const devicePatch& patch,
          T* srcData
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
    else
    {
        FatalErrorInFunction << "ERROR: " << patchFieldType <<
        " boundary condition is not implemented" << abort(FatalError);
    }
}

// Static constructor method with fixed value
template <template<class> class deviceField, typename T>
Foam::tmp<Foam::devicePatchField<deviceField,T>>
Foam::devicePatchField<deviceField, T>::New
(
    const word& patchFieldType,
    const word& fieldName,
    const devicePatch& patch,
          T value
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
    else
    {
        FatalErrorInFunction << "ERROR: " << patchFieldType <<
        " boundary condition is not implemented" << abort(FatalError);
    }
}

// Default destructor for the class
template <template<class> class deviceField, typename T>
Foam::devicePatchField<deviceField, T>::~devicePatchField()
{
}

// * * * * * * * * * * * *  Public Member Functions * * * * * * * * * * * *  //

// * * * * * * * * * * * * Private Member Functions  * * * * * * * * * * * * //

// * * * * * * * * * * * * * Non-member functions  * * * * * * * * * * * * * //

// * * * * * * * * * * * *  Explicit instantiations * * * * * * * * * * * *  //

template class Foam::devicePatchField<Foam::cpuField, Foam::label>;
template class Foam::devicePatchField<Foam::cpuField, Foam::scalar>;
template class Foam::devicePatchField<Foam::cpuField, Foam::vector>;

#ifdef have_cuda
template class Foam::devicePatchField<Foam::cudaField, Foam::label>;
template class Foam::devicePatchField<Foam::cudaField, Foam::scalar>;
template class Foam::devicePatchField<Foam::cudaField, Foam::vector>;
#endif

// ************************************************************************* //

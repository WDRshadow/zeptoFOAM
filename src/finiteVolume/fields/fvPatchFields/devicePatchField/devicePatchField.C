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
#include "tmp.H"


// * * * * * * * * * * * * * * * Constructors  * * * * * * * * * * * * * * * //

// Construct a specific field boundary definition by explicitly passing all the needed data.
template <template<class> class deviceField, typename T>
Foam::devicePatchField<deviceField, T>::devicePatchField
(
    const devicePatch&    patch,
    const deviceField<T>& internalField,
    const deviceMesh<deviceField>& mesh,
    const word&           type,
          T*              srcData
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
template <template<class> class deviceField, typename T>
Foam::devicePatchField<deviceField, T>::devicePatchField
(
        const devicePatch&    patch,
        const deviceField<T>& internalField,
        const deviceMesh<deviceField>& mesh,
        const word&           type,
              T               value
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
template <template<class> class deviceField, typename T>
Foam::devicePatchField<deviceField, T>::devicePatchField
(
    const devicePatchField<deviceField, T>& patchField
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
    tmp<devicePatchField<deviceField, T>> tmpfield \
        (                                          \
            new patchType<deviceField, T>          \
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
template <template<class> class deviceField, typename T>
Foam::tmp<Foam::devicePatchField<deviceField,T>>
Foam::devicePatchField<deviceField, T>::New
(
    const word& patchFieldType,
    const deviceField<T>& internalField,
    const deviceMesh<deviceField>& mesh,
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
    else if (patchFieldType == "processor")
    {
        newtmpPatchField(deviceProcessorPatchField, srcData)
    }
    else
    {
        FatalErrorInFunction << "ERROR: " << patchFieldType <<
        " boundary condition is not implemented" << abort(FatalError);
        newtmpPatchField(deviceEmptyPatchField, srcData)
    }
}

// Static constructor method with fixed value
template <template<class> class deviceField, typename T>
Foam::tmp<Foam::devicePatchField<deviceField,T>>
Foam::devicePatchField<deviceField, T>::New
(
    const word&           patchFieldType,
    const deviceField<T>& internalField,
    const deviceMesh<deviceField>& mesh,
    const devicePatch&    patch,
          T               value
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
    else
    {
        FatalErrorInFunction << "ERROR: " << patchFieldType <<
        " boundary condition is not implemented" << abort(FatalError);
        newtmpPatchField(deviceEmptyPatchField, value)
    }
}

// Default destructor for the class
template <template<class> class deviceField, typename T>
Foam::devicePatchField<deviceField, T>::~devicePatchField()
{
}


//template <template<class> class devField, typename T>
//template<class Type2>
//Foam::tmp<Foam::devicePatchField<devField,T>>
//Foam::devicePatchField<devField,T>::NewCalculatedType
//(
//    const devicePatchField<devField,Type2>& pf
//)
//{
//    return tmp<devicePatchField<devField,T>>
//    (
//        new devicePatchField<devField,T>
//        (
//            pf.type(),
//			deviceField<T>::deviceField<T>(pf.internalField().size(), const Foam::zero),
//			df.mesh(),
//			pf.patch(),
//			const Foam::zero
//        )
//    );
//}
// * * * * * * * * * * * *  Public Member Functions * * * * * * * * * * * *  //

//- Update the coefficients associated with the patch field
//  Sets Updated to true
template <template<class> class deviceField, typename T>
void Foam::devicePatchField<deviceField, T>::updateCoeffs()
{
    setUpdated(true);
    return;
}

//- Evaluate the patch field, sets updated() to false
template <template<class> class deviceField, typename T>
void Foam::devicePatchField<deviceField, T>::evaluate
(
    // const Pstream::commsTypes commsType =
    //     Pstream::commsTypes::blocking
)
{
    if (!updated())
    {
        updateCoeffs();
    }

    setUpdated(false);
    return;
};

// * * * * * * * * * * * * Private Member Functions  * * * * * * * * * * * * //

// * * * * * * * * * * * * * Non-member functions  * * * * * * * * * * * * * //

// * * * * * * * * * * * * * * * Member Operators  * * * * * * * * * * * * * //

//- Copies data from one patch to another already initialized
template <template<class> class deviceField, typename T>
void Foam::devicePatchField<deviceField, T>::operator=(const devicePatchField<deviceField, T>& patchFld)
{
    deviceField<T>::operator=(patchFld);
}

//- Copies a constant value to the whole patch
template <template<class> class deviceField, typename T>
void Foam::devicePatchField<deviceField, T>::operator=(const T& value)
{
    deviceField<T>::operator=(value);
}

// * * * * * * * * * * * *  Explicit instantiations * * * * * * * * * * * *  //

// ************************************************************************* //

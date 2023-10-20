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
    boundaryMeshPatch_(nullptr),
    patchIdx_(0),
    fieldName_("uninitialized"),
    patchName_("uninitialized"),
    name_("uninitialized"),
    type_("unknown"),
    nComp_(sizeof(T)/sizeof(scalar)),
    boundaryValues_()
{
}

// Construct a specific field boundary definition by explicitly passing all the needed data.
template <template<class> class deviceField, typename T>
Foam::devicePatchField<deviceField, T>::devicePatchField
(
    const deviceBoundaryMeshPatch& boundaryMeshPatch,
    const word&                    fieldName,
          label                    patchIdx,
    const word&                    type,
          T*                       srcData
):
    boundaryMeshPatch_((deviceBoundaryMeshPatch*) &boundaryMeshPatch),
    patchIdx_(patchIdx),
    fieldName_(fieldName),
    patchName_(boundaryMeshPatch.name()),
    name_(fieldName & "_" & BCdata_n & "_" & boundaryMeshPatch.name()),
    type_(type),
    nComp_(sizeof(T)/sizeof(scalar)),
    boundaryValues_(fieldName & "_" & BCdata_n & "_" & boundaryMeshPatch.name(), boundaryMeshPatch.size(), srcData)
{
}

// Initialize a field boundary patch. This constructor assumes that the boundary condition does not need internal states.
template <template<class> class deviceField, typename T>
Foam::devicePatchField<deviceField, T>::devicePatchField
(
        const deviceBoundaryMeshPatch& boundaryMeshPatch,
        const word&                    fieldName,
              label                    patchIdx,
        const word&                    type,
              T                        value
):
    boundaryMeshPatch_((deviceBoundaryMeshPatch*) &boundaryMeshPatch),
    patchIdx_(patchIdx),
    fieldName_(fieldName),
    patchName_(boundaryMeshPatch.name()),
    name_(fieldName & "_" & BCdata_n & "_" & boundaryMeshPatch.name()),
    type_(type),
    nComp_(sizeof(T)/sizeof(scalar)),
    boundaryValues_(fieldName & "_" & BCdata_n & "_" & boundaryMeshPatch.name(), boundaryMeshPatch.size(), value)
{
}


// static constructor method
template <template<class> class deviceField, typename T>    
Foam::tmp<Foam::devicePatchField<deviceField,T>> 
Foam::devicePatchField<deviceField, T>::New
(
    const word& patchFieldType,
    const word& fieldName,
    const label& patchIdx,
    const deviceBoundaryMeshPatch& boundaryMeshPatch,
    T* srcData
)
{
    if (patchFieldType == "fixedValue")
    {
        tmp<devicePatchField<deviceField, T>> tmpfield
        (
            new deviceFixedValuePatchField<deviceField, T>
            (
	         boundaryMeshPatch,
                 fieldName,
                 patchIdx,
                 patchFieldType,
                 srcData
            )
        );

	return tmpfield;
    }
    else if (patchFieldType == "zeroGradient")
    {
        tmp<devicePatchField<deviceField, T>> tmpfield
        (
            new deviceZeroGradientPatchField<deviceField, T>
            (
                 boundaryMeshPatch,
                 fieldName,
                 patchIdx,
                 patchFieldType,
                 srcData
            )
        );

        return tmpfield;
    }
    else if (patchFieldType == "empty")
    {
        tmp<devicePatchField<deviceField, T>> tmpfield
        (
            new deviceEmptyPatchField<deviceField, T>
            (
                 boundaryMeshPatch,
                 fieldName,
                 patchIdx,
                 patchFieldType,
                 srcData
            )
        );

        return tmpfield;
    }
    else if (patchFieldType == "noSlip")
    {
        tmp<devicePatchField<deviceField, T>> tmpfield
        (
            new deviceNoSlipPatchField<deviceField, T>
            (
                 boundaryMeshPatch,
                 fieldName,
                 patchIdx,
                 patchFieldType,
                 srcData
            )
        );

        return tmpfield;
    }
    else if (patchFieldType == "calculated")
    {
        tmp<devicePatchField<deviceField, T>> tmpfield
        (
            new deviceCalculatedPatchField<deviceField, T>
            (
                 boundaryMeshPatch,
                 fieldName,
                 patchIdx,
                 patchFieldType,
                 srcData
            )
        );

        return tmpfield;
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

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

#include "deviceBoundaryField.H"
#include "GeometricBoundaryField.H"
#include "volMesh.H"
#include "surfaceMesh.H"
#include "fvPatchField.H"
#include "fvsPatchField.H"
#include "deviceMesh.H"
#include "deviceGeometricField.H"
#include "deviceMixedPatchField.H"
#include "deviceInletOutletPatchField.H"
#include "deviceFixedMeanPatchField.H"

// * * * * * * * * * * * * * * * Constructors  * * * * * * * * * * * * * * * //

// Constructor from mesh only
template <typename T, class boundarySrcField>
Foam::deviceBoundaryField<T, boundarySrcField>::deviceBoundaryField
(
    const deviceField<T>&     internalField,
    const deviceMesh& mesh,
    const word patchFieldType
)
{
    label numPatches = mesh.boundaryMesh().size();
    patchFields_.resize(numPatches);
     // Initialization loop for the boundary patches
     for (label patchi=0; patchi<numPatches; patchi++)
     {
        word inPatchFieldType = patchFieldType;
        if (mesh.boundaryMesh()[patchi].type() == "processor")
        {
            inPatchFieldType = "processor";
        }
        this->patchFields_[patchi] = devicePatchField<T>::New
        (
            inPatchFieldType,
            internalField,
            mesh,
            mesh.boundaryMesh()[patchi],
            nullptr
        );
    }
}

// Constructor from OpenFOAM field
template <typename T, class boundarySrcField>
Foam::deviceBoundaryField<T, boundarySrcField>::deviceBoundaryField
(
    const deviceField<T>& internalField,
    const deviceMesh& mesh,
    boundarySrcField& boundaryField
)
{
    label numPatches = mesh.boundaryMesh().size();
    patchFields_.resize(numPatches);

    // Initialization loop for the boundary patches
    for (label patchi=0; patchi<numPatches; patchi++)
    {
        this->patchFields_[patchi] = devicePatchField<T>::New
        (
            boundaryField[patchi].type(),
            internalField,
            mesh,
            mesh.boundaryMesh()[patchi],
            static_cast<T*>(boundaryField[patchi].data())
        );
    }
}

// Constructor from reference value
template <typename T, class boundarySrcField>
Foam::deviceBoundaryField<T, boundarySrcField>::deviceBoundaryField
(
    const deviceField<T>& internalField,
    const deviceMesh& mesh,
    const T value,
    const word patchFieldType
)
{
    label numPatches = mesh.boundaryMesh().size();
    patchFields_.resize(numPatches);


    // Initialization loop for the boundary patches
    for (label patchi = 0; patchi < numPatches; patchi++)
    {
        word inPatchFieldType = patchFieldType;
        if (mesh.boundaryMesh()[patchi].type() == "processor")
        {
            inPatchFieldType = "processor";
        }
        this->patchFields_[patchi] = devicePatchField<T>::New
        (
            inPatchFieldType,
            internalField,
            mesh,
            mesh.boundaryMesh()[patchi],
            value
        );
    }
}

//// Copy constructor
//template <typename T, class boundarySrcField>
//Foam::deviceBoundaryField<T, boundarySrcField>::deviceBoundaryField
//(
//    const deviceBoundaryField<T, boundarySrcField>& bdryFld
//)
//{
//    label numPatches = bdryFld.numPatches();
//    patchFields_.resize(numPatches);
//
//    // Initialization loop for the boundary patches
//    for (label patchi = 0; patchi < numPatches; patchi++)
//    {
//        this->patchFields_[patchi] = devicePatchField<T>::New
//        (
//            bdryFld[patchi].type(),
//            bdryFld[patchi].internalField(),
//            bdryFld[patchi].mesh(),
//            bdryFld[patchi].mesh().boundaryMesh()[patchi],
//            bdryFld[patchi].cdata()
//        );
//    }
//}
// Copy constructor
template <typename T, class boundarySrcField>
Foam::deviceBoundaryField<T, boundarySrcField>::deviceBoundaryField
(
    const deviceField<T>& field,
    const deviceBoundaryField<T, boundarySrcField>& bdryFld
)
{
    label numPatches = bdryFld.numPatches();
    patchFields_.resize(numPatches);

    // Initialization loop for the boundary patches
    for (label patchi = 0; patchi < numPatches; patchi++)
    {
        this->patchFields_[patchi] = devicePatchField<T>::New
        (
            bdryFld[patchi].type(),
            field,
            bdryFld[patchi].mesh(),
            bdryFld[patchi].mesh().boundaryMesh()[patchi],
            bdryFld[patchi].cdata()
        );
    }
}

// Destructor for the class
template <typename T, class boundarySrcField>
Foam::deviceBoundaryField<T, boundarySrcField>::~deviceBoundaryField()
{
    patchFields_.resize(0);
}

// * * * * * * * * * * * *  Public Member Functions * * * * * * * * * * * *  //

template <typename T, class boundarySrcField>
void Foam::deviceBoundaryField<T, boundarySrcField>::updateCoeffs()
{
    for (int patchi=0; patchi<this->patchFields_.size(); ++patchi)
    {
        this->patchFields_[patchi].ref().updateCoeffs();
    }
}
//- Evaluate the patch field, sets updated() to false
template <typename T, class boundarySrcField>
void Foam::deviceBoundaryField<T, boundarySrcField>::evaluate
(
)
{
    const UPstream::commsTypes commsType = UPstream::defaultCommsType;
    const label startOfRequests = UPstream::nRequests();

    if
    (
        commsType == UPstream::commsTypes::blocking
     || commsType == UPstream::commsTypes::nonBlocking
    )
    {
        for (int patchi=0; patchi<this->patchFields_.size(); ++patchi)
        {
            this->patchFields_[patchi].ref().initEvaluate(commsType);
        }

        // Wait for outstanding requests
        if (commsType == Pstream::commsTypes::nonBlocking)
        {
            UPstream::waitRequests(startOfRequests);
        }

        for (int patchi=0; patchi<this->patchFields_.size(); ++patchi)
        {
            this->patchFields_[patchi].ref().evaluate(commsType);
        }
    }
    else if (commsType == UPstream::commsTypes::scheduled)
    {
        NotImplemented;
        //const lduSchedule& patchSchedule =
        //    bmesh_.mesh().globalData().patchSchedule();

        //for (const auto& schedEval : patchSchedule)
        //{
        //    const label patchi = schedEval.patch;
        //    auto& pfld = (*this)[patchi];

        //    if (schedEval.init)
        //    {
        //        pfld.initEvaluate(commsType);
        //    }
        //    else
        //    {
        //        pfld.evaluate(commsType);
        //    }
        //}
    }
    else
    {
        FatalErrorInFunction
            << "Unsupported communications type "
            << UPstream::commsTypeNames[commsType]
            << exit(FatalError);
    }
    return;
}

template <typename T, class boundarySrcField>
Foam::UPtrList<const Foam::devicelduInterfaceField>
Foam::deviceBoundaryField<T, boundarySrcField>::scalarInterfaces()
const
{
    UPtrList<const devicelduInterfaceField> list(this->numPatches());
    forAll(list, patchi)
    {
        const auto* lduPtr =
            isA<devicelduInterfaceField>(this->operator[](patchi));

        if (lduPtr)
        {
            list.set(patchi,lduPtr);
        }
    }
    return list;
}

// For each patch, copies boundary patch data from source pointer
template <typename T, class boundarySrcField>
void Foam::deviceBoundaryField<T, boundarySrcField>::copyIn(const boundarySrcField& boundaryField)
{
    for (int patchi=0; patchi<this->patchFields_.size(); ++patchi)
    {
        this->patchFields_[patchi].ref().copyIn(boundaryField[patchi].cdata());
    }
    return;
}

// For each patch, copies boundary patch data from array
template <typename T, class boundarySrcField>
void Foam::deviceBoundaryField<T, boundarySrcField>::copyIn(const T* const boundaryField)
{
    int offset = 0;
    for (int patchi=0; patchi<this->patchFields_.size(); ++patchi)
    {
        this->patchFields_[patchi].ref().copyIn(boundaryField+offset);
        offset += patchFields_[patchi].ref().size();
    }
    return;
}

// For each patch, copies boundary patch data to OpenFOAM boundary field
template <typename T, class boundarySrcField>
void Foam::deviceBoundaryField<T, boundarySrcField>::copyOut(boundarySrcField& boundaryField)
{
    for (int patchi=0; patchi<this->patchFields_.size(); ++patchi)
    {
        this->patchFields_[patchi].ref().copyOut(boundaryField[patchi].data());
    }
    return;
}

// For each patch, copies boundary patch data to array
template <typename T, class boundarySrcField>
void Foam::deviceBoundaryField<T, boundarySrcField>::copyOut(T* const boundaryField)
{
    int offset = 0;
    for (int patchi=0; patchi<this->patchFields_.size(); ++patchi)
    {
        this->patchFields_[patchi].ref().copyOut(boundaryField+offset);
        offset += patchFields_[patchi].ref().size();
    }
    return;
}

template <typename T, class boundarySrcField>
void Foam::deviceBoundaryField<T, boundarySrcField>::negate()
{
    for (int patchi=0; patchi<this->patchFields_.size(); ++patchi)
    {
        this->patchFields_[patchi].ref().negate();
    }
    return;
}

//- Sets up conditions of inletOutlet type
template <typename T, class boundarySrcField>
void Foam::deviceBoundaryField<T, boundarySrcField>::setUpInletOutlet
(
    deviceGeometricField<typename flux<T>::type, fvsPatchField, surfaceMesh>& phiPtr_,
    const T inletValue
)
{
    for (int patchi=0; patchi<this->patchFields_.size(); ++patchi)
    {
        if (this->patchFields_[patchi].ref().type() == "inletOutlet")
        {
            devicePatchField<T>& pFld = this->patchFields_[patchi].ref();
            deviceInletOutletPatchField<T>& pFldInletOutlet = *reinterpret_cast<deviceInletOutletPatchField<T>*>(&pFld);
            deviceGeometricField<typename flux<T>::type, fvsPatchField, surfaceMesh>** pFldInletOutletPhiPtrPtr = pFldInletOutlet.phiPtrPtr();
            pFldInletOutletPhiPtrPtr[0] = &phiPtr_;
            deviceMixedPatchField<T>& pFldMix = *reinterpret_cast<deviceMixedPatchField<T>*>(&pFld);
            deviceField<T>& pFldMixRefVal = pFldMix.refValue();
            pFldMixRefVal = inletValue;

        }
    }
    return;
}

//- Sets up conditions of inletOutlet type
template <typename T, class boundarySrcField>
void Foam::deviceBoundaryField<T, boundarySrcField>::setUpFixedMean
(
    const T value
)
{
    for (int patchi=0; patchi<this->patchFields_.size(); ++patchi)
    {
        if (this->patchFields_[patchi].ref().type() == "fixedMean")
        {
            devicePatchField<T>& pFld = this->patchFields_[patchi].ref();
            deviceFixedMeanPatchField<T>& pFldFM = *reinterpret_cast<deviceFixedMeanPatchField<T>*>(&pFld);
            pFldFM.updateMeanValue(value);
        }
    }
    return;
}
// * * * * * * * * * * * * Private Member Functions  * * * * * * * * * * * * //

// * * * * * * * * * * * * * Non-member functions  * * * * * * * * * * * * * //

// * * * * * * * * * * * *  Explicit instantiations * * * * * * * * * * * *  //

#define devSurfGeomBdryField(Type) Foam::GeometricBoundaryField<Type, Foam::fvPatchField, Foam::volMesh>
#define devVolGeomBdryField(Type)  Foam::GeometricBoundaryField<Type, Foam::fvsPatchField, Foam::surfaceMesh>

// Instantiate explicitly for all data types
#define makeDeviceBoundaryField(Field, bdryField)                                           \
    template class Foam::deviceBoundaryField<Foam::scalar, bdryField(Foam::scalar)>; \
    template class Foam::deviceBoundaryField<Foam::vector, bdryField(Foam::vector)>; \
    template class Foam::deviceBoundaryField<Foam::tensor, bdryField(Foam::tensor)>;

makeDeviceBoundaryField(Foam::deviceField, devVolGeomBdryField)
makeDeviceBoundaryField(Foam::deviceField, devSurfGeomBdryField)

// ************************************************************************* //

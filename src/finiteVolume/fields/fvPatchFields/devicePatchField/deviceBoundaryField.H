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

Class
    class deviceBoundaryField

Description
    Object used as a container of all the data needed to enforce the
    boundary conditions of a specific field.

SourceFiles
    deviceBoundaryFieldPatch.H
    deviceBoundaryField.H
    deviceBoundaryField.C
*/

#include "deviceBoundaryMesh.H"
#include "devicePatchField.H"
#include "devicelduInterfaceField.H"
#include "dataTypes.H"
#include "UPtrList.H"

#ifndef device_Boundary_Field_H
#define device_Boundary_Field_H

namespace Foam
{

// Forward Declarations
class devicelduInterfaceField;
template <typename T> class deviceVolumeField;
template <typename T> class deviceSurfaceField;

/*---------------------------------------------------------------------------*\
                  Class deviceBoundaryField Declaration
\*---------------------------------------------------------------------------*/

template <typename T, class boundarySrcField>
class deviceBoundaryField
{

private:

    // List of boundary patches
    List<tmp<devicePatchField<T>>> patchFields_;

public:

    // Constructor from mesh only
    deviceBoundaryField
    (
        const deviceField<T>& internalField,
        const deviceMesh& mesh,
        const word patchFieldType = "calculated"
    );

    // Constructor from OpenFOAM field
    deviceBoundaryField
    (
        const deviceField<T>& internalField,
        const deviceMesh& mesh,
        boundarySrcField& boundaryField
    );

    // Constructor from reference value
    deviceBoundaryField
    (
        const deviceField<T>& internalField,
        const deviceMesh& mesh,
        T value,
        const word patchFieldType = "calculated"
    );

    // Copy constructor
//    deviceBoundaryField
//    (
//        const deviceBoundaryField<T, boundarySrcField>& bdryFld
//    );

    // Copy constructor
    deviceBoundaryField
    (
        const deviceField<T>& field,
        const deviceBoundaryField<T, boundarySrcField>& bdryFld
    );
    // Destructor for the class
    ~deviceBoundaryField();

    // Destructor for the class
    label numPatches() const
    {
        return patchFields_.size();
    };

    // Get the nested patch definition
    const devicePatchField<T>& operator[](label patchi) const
    {
        return patchFields_[patchi]();
    };

    // Get the nested patch definition
    devicePatchField<T>& operator[](label patchi)
    {
        return patchFields_[patchi].ref();
    };

    //- Update patch coefficients
    void updateCoeffs();
    //- Evaluate the patch field, sets updated() to false
    void evaluate
    (
    );

    //- Return a list of pointers for each patch field with only those
    //- pointing to interfaces being set
    UPtrList<const devicelduInterfaceField> scalarInterfaces() const;

    // For each patch, copies boundary patch data from OpenFOAM boundary field
    void copyIn(const boundarySrcField& boundaryField);

    // For each patch, copies boundary patch data from source pointer
    void copyIn();

    // For each patch, copies boundary patch data from array
    void copyIn(const T* const boundaryField);

    // For each patch, copies boundary patch data to OpenFOAM boundary field
    void copyOut(boundarySrcField& boundaryField);

    // For each patch, copies boundary patch data to array
    void copyOut(T* const boundaryField);

    // Self explaining
    void negate();

    //- Sets up conditions of inletOutlet type
    void setUpInletOutlet
    (
        deviceSurfaceField<typename flux<T>::type>& phiPtr_,
        const T inletValue
    );

    //- Sets up conditions of fixedMean type
    void setUpFixedMean
    (
        const T value
    );
};

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

} // End namespace Foam

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

#endif

// ************************************************************************* //

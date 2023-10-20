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
    class devicePatchField

Description
    Base class to update the boundary conditions of a field.

SourceFiles
    devicePatchField.H
    devicePatchField.C

*/

#include "deviceBoundaryMeshPatch.H"
#ifdef have_cuda
#include "cudaField.H"
#endif
#include "cpuField.H"

#ifndef device_Patch_Field_H
#define device_Patch_Field_H

namespace Foam
{


/*---------------------------------------------------------------------------*\
              Class devicePatchField Declaration
\*---------------------------------------------------------------------------*/

static word BCdata_n = "BC data";

template <template<class> class deviceField, typename T>
class devicePatchField
:
    public refCount
{

private:

    // Pointer to the geometric description of the patch
    // It has to be a pointer, in this way it can change if the boundary geometry changes
    deviceBoundaryMeshPatch* boundaryMeshPatch_;

    // Patch index
    label patchIdx_;

    // Name of the field
    word fieldName_;

    // Name of the boundary patch
    word patchName_;

    // Name of the boundary condition
    word name_;

    // Type of the boundary condition
    word type_;

    // Number of field components
    label nComp_;

    // Type of boundary conditions
    deviceField<T> boundaryValues_;

public:

    // Constructors
   
    // Default constructor for the class
    devicePatchField();

    // Construct a specific field boundary definition by explicitly passing all the needed data.
    devicePatchField
    (
        const deviceBoundaryMeshPatch& boundaryMeshPatch,
        const word&                    fieldName = "uninitialized",
              label                    patchIdx = 0,
        const word&                    type = "unknown",
              T*                       srcData = nullptr
    );

    // Initialize a field boundary patch. This constructor assumes that the boundary condition does not need internal states.
    devicePatchField
    (
        const deviceBoundaryMeshPatch& boundaryMeshPatch,
        const word&                    fieldName,
              label                    patchIdx,
        const word&                    type,
              T                        value
    );

    // Default destructor for the class
    ~devicePatchField();

    // Selectors

    //- Return a pointer to a new devicePatchField
    static tmp<devicePatchField<deviceField,T>> New
    (
        const word& patchFieldType,
	const word& fieldName,
	const label& Idx,
        const deviceBoundaryMeshPatch& boundaryMeshPatch,
              T* srcData
    );

    // Get the pointer to the data needed to enforce the boundary condition
    deviceField<T>& boundaryValues() { return boundaryValues_; };

    // Returns the number of components in the field where to apply the boundary conditions
    label nComp() const { return nComp_; };

    // Name of the field
    const word& fieldName() const { return fieldName_; }

    // Name of the boundary patch
    const word& patchName() const { return patchName_; }

    // Name of the boundary condition
    const word& name() const { return name_; }

    // A Mesh Boundary Patch object that allows to access the geometrical description of the boundary condition
    const deviceBoundaryMeshPatch& boundaryMeshPatch() const { return *boundaryMeshPatch_; }

    // Return the type of the boundary conditions.
    const word& type() const { return type_; };

    // Kind of the patch
    const word&  meshPatchType()  const { return boundaryMeshPatch_->type();  };

    // Lower index in the patch
    const label& begin() const { return boundaryMeshPatch_->begin(); };

    // Higher index in the patch
    const label& end()   const { return boundaryMeshPatch_->end();   };

    // Number of faces in the current boundary patch
    label  size()  const { return boundaryMeshPatch_->size();  };

    // Copies boundary patch data from source pointer
    void copyIn(uint64 nElements = 0, uint64 offset = 0)  { boundaryValues_.copyIn(nElements, offset);  return; };

    // Copies boundary patch data into source pointer
    void copyOut(uint64 nElements = 0, uint64 offset = 0) { boundaryValues_.copyOut(nElements, offset); return; };

};


// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

} // End namespace Foam

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

#endif

// ************************************************************************* //

/*---------------------------------------------------------------------------*\
-------------------------------------------------------------------------------
    Copyright (C) 2023-2024 CINECA
    Copyright (C) 2011-2016 OpenFOAM Foundation
    Copyright (C) 2021 OpenCFD Ltd.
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

Class
    class deviceFixedValuePatchField

Description
    An object used to update the boundary conditions of a field using a
    Fixed value (Dirichlet) boundary condition

SourceFiles
    deviceFixedValuePatchField.H
    deviceFixedValuePatchField.C

*/

#include "one.H"
#include "devicePatch.H"
#include "devicePatchField.H"
#include "deviceField.H"

#ifndef device_Fixed_Value_Patch_Field_H
#define device_Fixed_Value_Patch_Field_H

namespace Foam
{


/*---------------------------------------------------------------------------*\
              Class deviceFixedValuePatchField Declaration
\*---------------------------------------------------------------------------*/

template <typename T>
class deviceFixedValuePatchField
:
    public devicePatchField<T>
{

private:

public:

    //- Runtime type information
    TypeName("fixedValue");

    // Construct a specific field boundary definition
    // by explicitly passing all the needed data.
    deviceFixedValuePatchField
    (
        const devicePatch&    boundaryMeshPatch,
        const deviceField<T>& internalField,
        const deviceMesh& mesh,
        const word&           type = "unknown",
        const T* srcData = nullptr
    );

    // Construct a specific field boundary definition
    // by explicitly passing all the needed data.
    deviceFixedValuePatchField
    (
        const devicePatch&    boundaryMeshPatch,
        const deviceField<T>& internalField,
        const deviceMesh& mesh,
        const word& type,
	const dictionary& dict,
        const T* srcData
    );

    // Initialize a field boundary patch. This constructor
    // assumes that the boundary condition does not need internal states.
    deviceFixedValuePatchField
    (
        const devicePatch&    boundaryMeshPatch,
        const deviceField<T>& internalField,
        const deviceMesh& mesh,
        const word&           type,
        const  T               value
    );

    // Default destructor for the class
    ~deviceFixedValuePatchField();

    // Member Functions

    //- True: this patch field fixes a value.
    virtual bool fixesValue() const { return true; }

    //- False: this patch field is not altered by assignment.
    virtual bool assignable() const { return false; }

    //- Return the matrix diagonal coefficients corresponding to the
    //  evaluation of the value of this patchField with given weights
    virtual tmp<deviceField<T>> valueInternalCoeffs
    (
        const tmp<deviceField<scalar>>&
    ) const;

    //- Return the matrix source coefficients corresponding to the
    //  evaluation of the value of this patchField with given weights
    virtual tmp<deviceField<T>> valueBoundaryCoeffs
    (
        const tmp<deviceField<scalar>>&
    ) const;

    //- Return the matrix diagonal coefficients corresponding to the
    //  evaluation of the gradient of this patchField
    virtual tmp<deviceField<T>> gradientInternalCoeffs() const;

    //- Return the matrix diagonal coefficients corresponding to the
    //  evaluation of the gradient of this patchField
    virtual tmp<deviceField<T>> gradientBoundaryCoeffs() const;

    //- Member Operators

        //- Copies data from one patch to another already initialized
        virtual void operator=(const devicePatchField<T>& fld) {}

        //- Copies data from one patch to another already initialized
        virtual void operator=(const deviceField<T>& fld) {}

        //- Copies data from one field to another already initialized
        virtual void operator=(const tmp<deviceField<T>>& tfld) {}

        //- Copies a constant value to the whole patch
        virtual void operator=(const T& value) {}
};

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

} // End namespace Foam

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

#endif

// ************************************************************************* //

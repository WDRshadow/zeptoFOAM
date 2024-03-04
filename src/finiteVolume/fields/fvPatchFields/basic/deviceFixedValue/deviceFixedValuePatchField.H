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
#ifdef have_cuda
#include "cudaField.H"
#else
#include "cpuField.H"
#endif

#ifndef device_Fixed_Value_Patch_Field_H
#define device_Fixed_Value_Patch_Field_H

namespace Foam
{


/*---------------------------------------------------------------------------*\
              Class deviceFixedValuePatchField Declaration
\*---------------------------------------------------------------------------*/

template <template<class> class deviceField, typename T>
class deviceFixedValuePatchField
:
    public devicePatchField<deviceField, T>
{

private:

public:

    // Construct a specific field boundary definition
    // by explicitly passing all the needed data.
    deviceFixedValuePatchField
    (
        const devicePatch&    boundaryMeshPatch,
        const deviceField<T>& internalField,
        const deviceMesh<deviceField>& mesh,
        const word&           type = "unknown",
        const T* srcData = nullptr
    );

    // Initialize a field boundary patch. This constructor
    // assumes that the boundary condition does not need internal states.
    deviceFixedValuePatchField
    (
        const devicePatch&    boundaryMeshPatch,
        const deviceField<T>& internalField,
        const deviceMesh<deviceField>& mesh,
        const word&           type,
              T               value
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
        virtual void operator=(const devicePatchField<deviceField, T>& fld) {}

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

/*---------------------------------------------------------------------------*\
-------------------------------------------------------------------------------
    Copyright (C) 2023-2024 CINECA
    Copyright (C) 2011-2016 OpenFOAM Foundation
    Copyright (C) 2023 OpenCFD Ltd.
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
    class deviceCalculatedPatchField

Description
    An object that does not apply any user BCs

SourceFiles
    deviceCalculatedPatchField.H
    deviceCalculatedPatchField.C

*/

#include "devicePatch.H"
#include "devicePatchField.H"
#include "deviceField.H"

#ifndef device_Calculated_Patch_Field_H
#define device_Calculated_Patch_Field_H

namespace Foam
{


/*---------------------------------------------------------------------------*\
              Class deviceCalculatedPatchField Declaration
\*---------------------------------------------------------------------------*/

template <typename T>
class deviceCalculatedPatchField
:
    public devicePatchField<T>
{

private:

public:

    TypeName("calculated");

    // Construct a specific field boundary definition by explicitly
    // passing all the needed data.
    deviceCalculatedPatchField
    (
        const devicePatch&    boundaryMeshPatch,
        const deviceField<T>& internalField,
        const deviceMesh& mesh,
        const word&           type = "unknown",
        const T* srcData = nullptr
    );

    // Construct a specific field boundary definition by explicitly
    // passing all the needed data.
    deviceCalculatedPatchField
    (
        const devicePatch&    boundaryMeshPatch,
        const deviceField<T>& internalField,
        const deviceMesh& mesh,
        const word& type,
	const dictionary& dict,
        const T* srcData
    );

    // Initialize a field boundary patch. This constructor assumes that
    // the boundary condition does not need internal states.
    deviceCalculatedPatchField
    (
        const devicePatch&    boundaryMeshPatch,
        const deviceField<T>& internalField,
        const deviceMesh& mesh,
        const word&           type,
        const  T               value
    );

    // Default destructor for the class
    ~deviceCalculatedPatchField();

    // Member Functions

    //- True: this patch field fixes a value.
    virtual bool fixesValue() const { return true; }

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
    virtual tmp<deviceField<T>> gradientInternalCoeffs() const
    {
        FatalErrorInFunction
            << "cannot be called for a deviceCalculatedFvPatchField"
            << "\n    on patch " << this->patch().name()
            << "\n    You are probably trying to solve for a field with a "
            "default boundary condition."
        << abort(FatalError);
        tmp<deviceField<T>> tfld
        (
            new deviceField<T>(this->size(), Zero)
        );
        return tfld;
    };

    //- Return the matrix diagonal coefficients corresponding to the
    //  evaluation of the gradient of this patchField
    virtual tmp<deviceField<T>> gradientBoundaryCoeffs() const
    {
        FatalErrorInFunction
            << "cannot be called for a deviceCalculatedFvPatchField"
            << "\n    on patch " << this->patch().name()
            << "\n    You are probably trying to solve for a field with a "
            "default boundary condition."
        << abort(FatalError);
        tmp<deviceField<T>> tfld
        (
            new deviceField<T>(this->size(), Zero)
        );
        return tfld;
    };
};

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

} // End namespace Foam

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

#endif

// ************************************************************************* //

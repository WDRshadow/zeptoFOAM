/*---------------------------------------------------------------------------*\
-------------------------------------------------------------------------------
    Copyright (C) 2023-2024 CINECA
    Copyright (C) 2012-2016 OpenFOAM Foundation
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
    This boundary condition extrapolates field to the patch using the near-cell
    values and adjusts the distribution to match the specified, optionally
    time-varying, mean value.

Usage
    \table
        Property     | Description             | Required    | Default value
        meanValue    | mean value Function1    | yes         |
    \endtable

    Example of the boundary condition specification:
    \verbatim
    <patchName>
    {
        type            fixedMean;
        meanValue       1.0;
    }
    \endverbatim

SourceFiles
    deviceFixedMeanPatchField.H
    deviceFixedMeanPatchField.C

*/

#include "devicePatch.H"
#include "deviceFixedValuePatchField.H"
#include "deviceField.H"
#include "deviceFixedMeanPatchFieldExecutor.H"

#ifndef device_FixedMean_Patch_Field_H
#define device_FixedMean_Patch_Field_H

namespace Foam
{


/*---------------------------------------------------------------------------*\
              Class deviceFixedMeanPatchField Declaration
\*---------------------------------------------------------------------------*/

template <typename T>
class deviceFixedMeanPatchField
:
    public deviceFixedValuePatchField<T>
{

private:

    // Executor associated with deviceFixedMeanPatchField. (CPU, GPU, openMP, etc.)
    static deviceFixedMeanPatchFieldExecutor exec_;

    // Mean value
    T meanValue_;

public:

    TypeName("fixedMean");

    // Construct a specific field boundary definition by explicitly passing all the needed data.
    deviceFixedMeanPatchField
    (
        const devicePatch&    boundaryMeshPatch,
        const deviceField<T>& internalField,
        const deviceMesh& mesh,
        const word&           type = "unknown",
        const T* srcData = nullptr
    );

    // Construct a specific field boundary definition by explicitly passing all the needed data.
    deviceFixedMeanPatchField
    (
        const devicePatch&    boundaryMeshPatch,
        const deviceField<T>& internalField,
        const deviceMesh& mesh,
        const word& type,
	const dictionary& dict,
        const T* srcData
    );

    // Initialize a field boundary patch. This constructor assumes that the boundary condition does not need internal states.
    deviceFixedMeanPatchField
    (
        const devicePatch&    boundaryMeshPatch,
        const deviceField<T>& internalField,
        const deviceMesh& mesh,
        const word&           type,
        const  T               value
    );

    // Default destructor for the class
    ~deviceFixedMeanPatchField();


    //- Update the coefficients associated with the patch field
    virtual void updateCoeffs();

    //- Update the coefficients associated with the patch field
    virtual void updateMeanValue(const T value);
};

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

} // End namespace Foam

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

#endif

// ************************************************************************* //

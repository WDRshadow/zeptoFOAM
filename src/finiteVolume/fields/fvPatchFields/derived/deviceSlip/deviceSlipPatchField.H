/*---------------------------------------------------------------------------*\
-------------------------------------------------------------------------------
    Copyright (C) 2023-2024 CINECA
    Copyright (C) 2016 OpenFOAM Foundation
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
    fixed null value (Dirichlet) boundary condition

SourceFiles
    deviceSlipPatchField.H
    deviceSlipPatchField.C

*/

#include "devicePatch.H"
#include "deviceBasicSymmetryPatchField.H"
#include "deviceField.H"

#ifndef device_Slip_Patch_Field_H
#define device_Slip_Patch_Field_H

namespace Foam
{


/*---------------------------------------------------------------------------*\
              Class deviceSlipPatchField Declaration
\*---------------------------------------------------------------------------*/

template <typename T>
class deviceSlipPatchField
:
    public deviceBasicSymmetryPatchField<T>
{

private:

public:

    TypeName("slip");

    // Construct a specific field boundary definition by explicitly passing all the needed data.
    deviceSlipPatchField
    (
        const devicePatch&    boundaryMeshPatch,
        const deviceField<T>& internalField,
        const deviceMesh& mesh,
        const word&           type = "unknown",
        const T* srcData = nullptr
    );

    // Construct a specific field boundary definition by explicitly passing all the needed data.
    deviceSlipPatchField
    (
        const devicePatch&    boundaryMeshPatch,
        const deviceField<T>& internalField,
        const deviceMesh& mesh,
        const word& type,
	const dictionary& dict,
        const T* srcData
    );

    // Initialize a field boundary patch. This constructor assumes that the boundary condition does not need internal states.
    deviceSlipPatchField
    (
        const devicePatch&    boundaryMeshPatch,
        const deviceField<T>& internalField,
        const deviceMesh& mesh,
        const word&           type,
        const  T               value
    );

    // Default destructor for the class
    ~deviceSlipPatchField();

    // Member functions

        // Attributes

            //- Return false: this patch field is not altered by assignment
            virtual bool assignable() const
            {
                return false;
            }


};

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

} // End namespace Foam

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

#endif

// ************************************************************************* //

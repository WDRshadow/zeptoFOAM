/*---------------------------------------------------------------------------*\
-------------------------------------------------------------------------------
    Copyright (C) 2023-2024 CINECA
    Copyright (C) 2011-2017 OpenFOAM Foundation
    Copyright (C) 2019-2023 OpenCFD Ltd.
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
    Foam::deviceSymmetryPatchField

Group
    grpConstraintBoundaryConditions

Description
    This boundary condition enforces a symmetry constraint

Usage
    Example of the boundary condition specification:
    \verbatim
    <patchName>
    {
        type            symmetry;
    }
    \endverbatim

SourceFiles
    deviceSymmetryPatchField.C
    deviceSymmetryPatchFields.C
    deviceSymmetryPatchFields.H
    deviceSymmetryPatchFieldsFwd.H

\*---------------------------------------------------------------------------*/

#ifndef deviceSymmetryPatchField_H
#define deviceSymmetryPatchField_H

#include "deviceBasicSymmetryPatchField.H"
// #include "symmetryFvPatch.H"

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

namespace Foam
{

/*---------------------------------------------------------------------------*\
                         Class deviceSymmetryPatchField Declaration
\*---------------------------------------------------------------------------*/

template<class Type>
class deviceSymmetryPatchField
:
    public deviceBasicSymmetryPatchField<Type>
{
public:

    //- Runtime type information
    TypeName("symmetry");

    // Constructors

        //- Construct from patch and internal field
        deviceSymmetryPatchField
        (
            const devicePatch& boundaryMeshPatch,
            const deviceField<Type>& internalField,
            const deviceMesh& mesh,
            const word& type = "unknown",
            const Type* srcData = nullptr
        );

    //- Construct from patch and internal field
        deviceSymmetryPatchField
        (
            const devicePatch& boundaryMeshPatch,
            const deviceField<Type>& internalField,
            const deviceMesh& mesh,
            const word& type,
	    const dictionary& dict,
            const Type* srcData
        );

        //- Construct from patch and internal field
        deviceSymmetryPatchField
        (
            const devicePatch& boundaryMeshPatch,
            const deviceField<Type>& internalField,
            const deviceMesh& mesh,
            const word& type,
            const Type value
        );

        //- Construct as copy
        deviceSymmetryPatchField
        (
            const deviceSymmetryPatchField<Type>&
        );

        //- Construct as copy setting internal field reference
        /* deviceSymmetryPatchField
        (
            const deviceSymmetryPatchField<Type>&,
            const DimensionedField<Type, volMesh>&
        ); */

        //- Return a clone
        /* virtual tmp<fvPatchField<Type>> clone() const
        {
            return fvPatchField<Type>::Clone(*this);
        } */

        //- Clone with an internal field reference
        /* virtual tmp<fvPatchField<Type>> clone
        (
            const DimensionedField<Type, volMesh>& iF
        ) const
        {
            return fvPatchField<Type>::Clone(*this, iF);
        } */
};


// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

} // End namespace Foam

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

/* #ifdef NoRepository
    #include "deviceSymmetryPatchField.C"
#endif */

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

#endif

// ************************************************************************* //

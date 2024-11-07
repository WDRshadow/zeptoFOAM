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
    Foam::deviceBasicSymmetryPatchField

Group
    grpConstraintBoundaryConditions

Description
    A symmetry patch.
    The "value" entry is NO_READ, NO_WRITE.

SourceFiles
    deviceBasicSymmetryPatchField.C

\*---------------------------------------------------------------------------*/

#ifndef deviceBasicSymmetryPatchField_H
#define deviceBasicSymmetryPatchField_H

#include "deviceTransformPatchField.H"
// #include "symmetryFvPatch.H"

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

namespace Foam
{

/*---------------------------------------------------------------------------*\
                 Class deviceBasicSymmetryPatchField Declaration
\*---------------------------------------------------------------------------*/

template<class Type>
class deviceBasicSymmetryPatchField
:
    public deviceTransformPatchField<Type>
{
private:
        // Return field with the patch face unit normals
        tmp<deviceField<vector>> nf() const;

        // Pow function
        tmp<deviceField<Type>> pow
        (
            const deviceField<vector>& fld
        ) const;

public:

    // Constructors

        //- Construct from patch and internal field
        deviceBasicSymmetryPatchField
        (
            const devicePatch& boundaryMeshPatch,
            const deviceField<Type>& internalField,
            const deviceMesh& mesh,
            const word& type = "unknown",
            const Type* srcData = nullptr
        );

        //- Construct from patch and internal field
        deviceBasicSymmetryPatchField
        (
            const devicePatch& boundaryMeshPatch,
            const deviceField<Type>& internalField,
            const deviceMesh& mesh,
            const word& type,
	    const dictionary& dict,
            const Type* srcData
        );

        //- Construct from patch and internal field
        deviceBasicSymmetryPatchField
        (
            const devicePatch& boundaryMeshPatch,
            const deviceField<Type>& internalField,
            const deviceMesh& mesh,
            const word& type,
            const Type value
        );

        //- Construct as copy
        deviceBasicSymmetryPatchField
        (
            const deviceBasicSymmetryPatchField<Type>&
        );

        //- Construct as copy setting internal deviceField reference
        /* deviceBasicSymmetryPatchField
        (
            const deviceBasicSymmetryPatchField<Type>&,
            const DimensionedField<Type, volMesh>&
        ); */

        //- Return a clone
        /* virtual tmp<fvPatchField<Type>> clone() const
        {
            return fvPatchField<Type>::Clone(*this);
        } */

        //- Clone with an internal deviceField reference
        /* virtual tmp<fvPatchField<Type>> clone
        (
            const DimensionedField<Type, volMesh>& iF
        ) const
        {
            return fvPatchField<Type>::Clone(*this, iF);
        } */


    // Member Functions

        //- Return gradient at boundary
        virtual tmp<deviceField<Type>> snGrad() const;

        //- Evaluate the patch deviceField
        virtual void evaluate
        (
            const Pstream::commsTypes commsType // = Pstream::commsTypes::buffered
        );

        //- Return face-gradient transform diagonal
        virtual tmp<deviceField<Type>> snGradTransformDiag() const;


    // Member Operators

        //- Inherit assignment operators
        using deviceTransformPatchField<Type>::operator=;
};


// * * * * * * * * * * * Template Specialisations  * * * * * * * * * * * * * //

template<>
tmp<deviceField<scalar>> deviceBasicSymmetryPatchField<scalar>::snGrad() const;

template<>
void deviceBasicSymmetryPatchField<scalar>::evaluate
(
    const Pstream::commsTypes commsType
);

template<>
tmp<deviceField<scalar>>
deviceBasicSymmetryPatchField<scalar>::pow
(
    const deviceField<vector>& fld
) const;
template<>
tmp<deviceField<vector>>
deviceBasicSymmetryPatchField<vector>::pow
(
    const deviceField<vector>& fld
) const;
template<>
tmp<deviceField<tensor>>
deviceBasicSymmetryPatchField<tensor>::pow
(
    const deviceField<vector>& fld
) const;

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

} // End namespace Foam

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

/* #ifdef NoRepository
    #include "deviceBasicSymmetryPatchField.C"
#endif */

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

#endif

// ************************************************************************* //

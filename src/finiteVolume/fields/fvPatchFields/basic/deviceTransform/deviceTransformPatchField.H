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
    Foam::deviceTransformPatchField

Group
    grpGenericBoundaryConditions

Description
    Intermediate layer (not used directly as a user boundary condition).

SourceFiles
    deviceTransformPatchField.C

\*---------------------------------------------------------------------------*/

#ifndef Foam_deviceTransformPatchField_H
#define Foam_deviceTransformPatchField_H

#include "devicePatchField.H"

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

namespace Foam
{

/*---------------------------------------------------------------------------*\
                        Class transformFvPatch Declaration
\*---------------------------------------------------------------------------*/

template<class Type>
class deviceTransformPatchField
:
    public devicePatchField<Type>
{
public:

    //- Runtime type information
    // TypeName("transform");

    // Constructors

        //- Construct from patch and internal field
        deviceTransformPatchField
        (
            const devicePatch& boundaryMeshPatch,
            const deviceField<Type>& internalField,
            const deviceMesh& mesh,
            const word& type = "unknown",
            const Type* srcData = nullptr
        );

        //- Construct from patch and internal field
        deviceTransformPatchField
        (
            const devicePatch& boundaryMeshPatch,
            const deviceField<Type>& internalField,
            const deviceMesh& mesh,
            const word& type,
	    const dictionary& dict,
            const Type* srcData
        );

        //- Construct from patch and internal field
        deviceTransformPatchField
        (
            const devicePatch& boundaryMeshPatch,
            const deviceField<Type>& internalField,
            const deviceMesh& mesh,
            const word& type,
            const Type value
        );

        //- Construct as copy
        deviceTransformPatchField
        (
            const deviceTransformPatchField<Type>&
        );

        //- Construct as copy setting internal field reference
        /* deviceTransformPatchField
        (
            const deviceTransformPatchField<Type>&,
            const DimensionedField<Type, volMesh>&
        ); */

        //- Return a clone
        /* virtual tmp<devicePatchField<Type>> clone() const = 0; */

        //- Construct and return a clone setting internal field reference
        /* virtual tmp<devicePatchField<Type>> clone
        (
            const DimensionedField<Type, volMesh>&
        ) const = 0; */


    // Member Functions

        //- True: this patch field is altered by assignment.
        // virtual bool assignable() const { return true; }

        // Evaluation functions

            //- Return gradient at boundary
            virtual tmp<deviceField<Type>> snGrad() const = 0;

            //- Return face-gradient transform diagonal
            virtual tmp<deviceField<Type>> snGradTransformDiag() const = 0;

            //- Return the matrix diagonal coefficients corresponding to the
            //  evaluation of the value of this patchField with given weights
            virtual tmp<deviceField<Type>> valueInternalCoeffs
            (
                const tmp<deviceField<scalar>>&
            ) const;

            //- Return the matrix source coefficients corresponding to the
            //  evaluation of the value of this patchField with given weights
            virtual tmp<deviceField<Type>> valueBoundaryCoeffs
            (
                const tmp<deviceField<scalar>>&
            ) const;

            //- Return the matrix diagonal coefficients corresponding to the
            //  evaluation of the gradient of this patchField
            virtual tmp<deviceField<Type>> gradientInternalCoeffs() const;

            //- Return the matrix source coefficients corresponding to the
            //  evaluation of the gradient of this patchField
            virtual tmp<deviceField<Type>> gradientBoundaryCoeffs() const;


    // Member operators

        virtual void operator=(const devicePatchField<Type>&);
};


// * * * * * * * * * * * Template Specialisations  * * * * * * * * * * * * * //

template<>
tmp<deviceField<scalar>> deviceTransformPatchField<scalar>::valueInternalCoeffs
(
    const tmp<deviceField<scalar>>&
) const;

template<>
tmp<deviceField<scalar>> deviceTransformPatchField<scalar>::gradientInternalCoeffs() const;


// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

} // End namespace Foam

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

/* #ifdef NoRepository
    #include "deviceTransformPatchField.C"
#endif */

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

#endif

// ************************************************************************* //

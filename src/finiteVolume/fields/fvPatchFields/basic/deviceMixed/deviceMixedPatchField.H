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
    Foam::deviceMixedPatchField

Group
    grpGenericBoundaryConditions

Description
    This boundary condition provides a base class for 'mixed' type boundary
    conditions, i.e. conditions that mix fixed value and patch-normal gradient
    conditions.

    The respective contributions from each is determined by a weight field:

        \f[
            x_p = w x_p + (1-w) \left(x_c + \frac{\nabla_\perp x}{\Delta}\right)
        \f]

    where
    \vartable
        x_p   | patch values
        x_c   | patch internal cell values
        \Delta| inverse distance from face centre to internal cell centre
        w     | weighting values (0-1)
    \endvartable


Usage
    \table
        Property     | Description                          | Required | Default
        refValue     | fixed value                          | yes |
        refGradient  | patch normal gradient                | yes |
        valueFraction | value weighting (0-1)               | yes |
    \endtable

Note
    This condition is not usually applied directly; instead, use a derived
    mixed condition such as \c inletOutlet

See also
    Foam::inletOutletFvPatchField

SourceFiles
    deviceMixedPatchField.C

\*---------------------------------------------------------------------------*/

#ifndef Foam_mixedFvPatchField_H
#define Foam_mixedFvPatchField_H

#include "fvPatchFieldMapper.H"
#include "devicePatchField.H"

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

namespace Foam
{

/*---------------------------------------------------------------------------*\
                      Class deviceMixedPatchField Declaration
\*---------------------------------------------------------------------------*/

template<class Type>
class deviceMixedPatchField
:
    public devicePatchField<Type>
{
    // Private Data

        //- Value field
        deviceField<Type> refValue_;

        //- Normal gradient field
        deviceField<Type> refGrad_;

        //- Fraction (0-1) of value used for boundary condition
        deviceField<scalar> valueFraction_;

        //- Source field
        deviceField<Type> source_;

protected:

        //- Read the 'refValue', 'refGradient' and 'valueFraction' entries
        //- into their respective places.
        //  The reading can be optional (default), mandatory etc.
        //  If 'refValue' is to be read, refGradient and valueFraction must
        //  also exist.
        //  \returns True on success
        bool readMixedEntries
        (
            const dictionary& dict,
            IOobjectOption::readOption readOpt = IOobjectOption::LAZY_READ
        );


public:

    //- Runtime type information
    // TypeName("mixed");

    // Constructors

        //- Construct from patch and internal field
        deviceMixedPatchField
        (
            const devicePatch& boundaryMeshPatch,
            const deviceField<Type>& internalField,
            const deviceMesh& mesh,
            const word& type = "unknown",
            const Type* srcData = nullptr
        );

	//- Construct from patch and internal field
        deviceMixedPatchField
        (
            const devicePatch& boundaryMeshPatch,
            const deviceField<Type>& internalField,
            const deviceMesh& mesh,
            const word& type,
	    const dictionary& dict,
            const Type* srcData
        );

        //- Construct from patch and internal field,
        //- initialise as zero-gradient
        deviceMixedPatchField
        (
            const devicePatch& boundaryMeshPatch,
            const deviceField<Type>& internalField,
            const deviceMesh& mesh,
            const word& type,
            const Type value
        );

        //- Construct as copy
        deviceMixedPatchField
        (
            const deviceMixedPatchField<Type>&
        );

        //- Construct from patch, internal field and dictionary
        /* deviceMixedPatchField
        (
            const devicePatch&,
            const deviceField<Type>&,
            const dictionary&,
            //! The "refValue", "refGradient", "valueFraction" entries
            //! (default: mandatory)
            IOobjectOption::readOption requireMixed = IOobjectOption::MUST_READ
        );

        //- Construct by mapping the given deviceMixedPatchField onto a new patch
        deviceMixedPatchField
        (
            const deviceMixedPatchField<Type>&,
            const devicePatch&,
            const deviceField<Type>&,
            const fvPatchFieldMapper&
        ); */

        //- Construct and return a clone
        /* virtual tmp<devicePatchField<Type>> clone() const
        {
            return tmp<devicePatchField<Type>>
            (
                new deviceMixedPatchField<Type>(*this)
            );
        } */

        //- Construct as copy setting internal field reference
        /* deviceMixedPatchField
        (
            const deviceMixedPatchField<Type>&,
            const deviceField<Type>&
        ); */

        //- Construct and return a clone setting internal field reference
        /* virtual tmp<devicePatchField<Type>> clone
        (
            const deviceField<Type>& iF
        ) const
        {
            return tmp<devicePatchField<Type>>
            (
                new deviceMixedPatchField<Type>(*this, iF)
            );
        } */


    // Member Functions

        //- True: this patch field fixes a value.
        virtual bool fixesValue() const { return true; }

        //- False: this patch field is not altered by assignment.
        virtual bool assignable() const { return false; }


        // Return defining fields

            virtual deviceField<Type>& refValue()
            {
                return refValue_;
            }

            virtual const deviceField<Type>& refValue() const
            {
                return refValue_;
            }

            virtual deviceField<Type>& refGrad()
            {
                return refGrad_;
            }

            virtual const deviceField<Type>& refGrad() const
            {
                return refGrad_;
            }

            virtual deviceField<scalar>& valueFraction()
            {
                return valueFraction_;
            }

            virtual const deviceField<scalar>& valueFraction() const
            {
                return valueFraction_;
            }

            virtual deviceField<Type>& source()
            {
                return source_;
            }

            virtual const deviceField<Type>& source() const
            {
                return source_;
            }


        // Mapping functions

            //- Map (and resize as needed) from self given a mapping object
            /* virtual void autoMap
            (
                const fvPatchFieldMapper&
            );

            //- Reverse map the given devicePatchField onto this devicePatchField
            virtual void rmap
            (
                const devicePatchField<Type>&,
                const labelList&
            ); */


        // Evaluation functions

            //- Return gradient at boundary
            virtual tmp<deviceField<Type>> snGrad() const;

            //- Evaluate the patch field
            virtual void evaluate
            (
                const Pstream::commsTypes commsType =
                    Pstream::commsTypes::blocking
            );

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


        //- Write
        // virtual void write(Ostream&) const;


    // Member operators
        #define makeMixedPatchOperator(Op, argType)           \
            virtual void operator Op(const argType& fld)      \
            {                                                 \
                tmp<deviceField<Type>> tfld1 = this->clone(); \
                tfld1.ref().operator Op(fld);                 \
                tmp<deviceField<Type>> tfld2 = lerp           \
                (                                             \
                    tfld1(),                                  \
                    this->refValue_,                          \
                    this->valueFraction_                      \
                );                                            \
                deviceField<Type>::operator=(tfld2());        \
            }

        // makeMixedPatchOperator(=, deviceList<Type>)

        makeMixedPatchOperator(=, devicePatchField<Type>)
        makeMixedPatchOperator(+=, devicePatchField<Type>)
        makeMixedPatchOperator(-=, devicePatchField<Type>)
        makeMixedPatchOperator(*=, devicePatchField<scalar>)
        makeMixedPatchOperator(/=, devicePatchField<scalar>)

        makeMixedPatchOperator(+=, deviceField<Type>)
        makeMixedPatchOperator(-=, deviceField<Type>)

        makeMixedPatchOperator(*=, deviceField<scalar>)
        makeMixedPatchOperator(/=, deviceField<scalar>)

        makeMixedPatchOperator(=, Type)
        makeMixedPatchOperator(+=, Type)
        makeMixedPatchOperator(-=, Type)
        makeMixedPatchOperator(*=, scalar)
        makeMixedPatchOperator(/=, scalar)

};


// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

} // End namespace Foam

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

/* #ifdef NoRepository
    #include "deviceMixedPatchField.C"
#endif */

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

#endif

// ************************************************************************* //

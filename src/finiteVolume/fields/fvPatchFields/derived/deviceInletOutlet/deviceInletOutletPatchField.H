/*---------------------------------------------------------------------------*\
-------------------------------------------------------------------------------
    Copyright (C) 2023-2024 CINECA
    Copyright (C) 2011-2016 OpenFOAM Foundation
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
    Foam::deviceInletOutletPatchField

Group
    grpOutletBoundaryConditions

Description
    This boundary condition provides a generic outflow condition, with
    specified inflow for the case of return flow.

Usage
    \table
        Property     | Description             | Required    | Default value
        phi          | Flux field name         | no          | phi
        inletValue   | Inlet value for reverse flow | yes    |
        value        | initial field value          | optional |
    \endtable
    Example of the boundary condition specification:
    \verbatim
    <patchName>
    {
        type            inletOutlet;
        phi             phi;
        inletValue      uniform 0;
        value           uniform 0;
    }
    \endverbatim
    The mode of operation is determined by the sign of the flux across the
    patch faces.

Note
    Sign conventions:
    - Positive flux (out of domain): apply zero-gradient condition
    - Negative flux (into domain): apply the "inletValue" fixed-value

See also
    Foam::deviceMixedPatchField
    Foam::zeroGradientFvPatchField
    Foam::outletInletFvPatchField

SourceFiles
    deviceInletOutletPatchField.C

\*---------------------------------------------------------------------------*/

#ifndef Foam_deviceInletOutletPatchField_H
#define Foam_deviceInletOutletPatchField_H

#include "deviceMixedPatchField.H"
#include "fvsPatchField.H"
#include "surfaceMesh.H"
#include "deviceSurfaceFieldsFwd.H"


// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

namespace Foam
{

/*---------------------------------------------------------------------------*\
                   Class deviceInletOutletPatchField Declaration
\*---------------------------------------------------------------------------*/

template<class Type>
class deviceInletOutletPatchField
:
    public deviceMixedPatchField<Type>
{
protected:

    // Protected Data

    //- Pointer to flux field
    mutable deviceGeometricField<typename flux<Type>::type, fvsPatchField, surfaceMesh>* phiPtr_;


public:

    //- Runtime type information
    TypeName("inletOutlet");

    // Constructors

        //- Construct from patch and internal field
        deviceInletOutletPatchField
        (
            const devicePatch& boundaryMeshPatch,
            const deviceField<Type>& internalField,
            const deviceMesh& mesh,
            const word& type = "unknown",
            const Type* srcData = nullptr
        );

        //- Construct from patch and internal field
        deviceInletOutletPatchField
        (
            const devicePatch& boundaryMeshPatch,
            const deviceField<Type>& internalField,
            const deviceMesh& mesh,
            const word& type,
	    const dictionary& dict,
            const Type* srcData
        );

        //- Construct from patch and internal field
        deviceInletOutletPatchField
        (
            const devicePatch& boundaryMeshPatch,
            const deviceField<Type>& internalField,
            const deviceMesh& mesh,
            const word& type,
            Type value
        );

        //- Construct as copy
        deviceInletOutletPatchField
        (
            const deviceInletOutletPatchField<Type>&
        );

        //- Construct from patch, internal field and dictionary
        /* deviceInletOutletPatchField
        (
            const fvPatch&,
            const deviceField<Type>&,
            const dictionary&
        );

        //- Construct by mapping given deviceInletOutletPatchField onto a new patch
        deviceInletOutletPatchField
        (
            const deviceInletOutletPatchField<Type>&,
            const fvPatch&,
            const deviceField<Type>&,
            const fvPatchFieldMapper&
        );

        //- Construct and return a clone
        virtual tmp<devicePatchField<Type>> clone() const
        {
            return tmp<devicePatchField<Type>>
            (
                new deviceInletOutletPatchField<Type>(*this)
            );
        }

        //- Construct as copy setting internal field reference
        deviceInletOutletPatchField
        (
            const deviceInletOutletPatchField<Type>&,
            const deviceField<Type>&
        );

        //- Construct and return a clone setting internal field reference
        virtual tmp<devicePatchField<Type>> clone
        (
            const deviceField<Type>& iF
        ) const
        {
            return tmp<devicePatchField<Type>>
            (
                new deviceInletOutletPatchField<Type>(*this, iF)
            );
        } */


    // Member functions

        //- Returns pointer to flux field.
        deviceGeometricField<typename flux<Type>::type, fvsPatchField, surfaceMesh>** phiPtrPtr() { return &phiPtr_; }

        //- True: this patch field is altered by assignment.
        virtual bool assignable() const { return true; }


        //- Update the coefficients associated with the patch field
        virtual void updateCoeffs();

        //- Write
        // virtual void write(Ostream&) const;


    // Member operators

        // virtual void operator=(const devicePatchField<Type>& pvf);
};


// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

} // End namespace Foam

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

/* #ifdef NoRepository
    #include "deviceInletOutletPatchField.C"
#endif */

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

#endif

// ************************************************************************* //

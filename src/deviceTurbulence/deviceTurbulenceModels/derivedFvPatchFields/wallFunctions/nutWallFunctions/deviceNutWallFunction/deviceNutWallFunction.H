/*---------------------------------------------------------------------------*\
-------------------------------------------------------------------------------
    Copyright (C) 2023-2024 CINECA
    Copyright (C) 2013-2015 OpenFOAM Foundation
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
    Foam::deviceNutWallFunction

Group
    grpWallFunctions

Description
    The class \c nutWallFunction is an abstract base class that
    hosts \f$y^+\f$ calculation methods and common functions for
    \c nut wall-function boundary conditions.

Usage
    Example of the boundary condition specification:
    \verbatim
    <patchName>
    {
        // Top-level entries
        ...

        // Optional entries
        U             U;

        // Inherited entries
        ...
    }
    \endverbatim

    where the entries mean:
    \table
      Property  | Description                    | Type   | Reqd  | Deflt
      U         | Name of operand velocity field | word   | no    | U
    \endtable

    The inherited entries are elaborated in:
      - \link fixedValueFvPatchFields.H \endlink
      - \link wallFunctionCoefficients.H \endlink

SourceFiles
    deviceNutWallFunction.C

\*---------------------------------------------------------------------------*/

#ifndef deviceNutWallFunction_H
#define deviceNutWallFunction_H

#include "deviceFixedValuePatchField.H"
#include "wallFunctionCoefficients.H"
#include "fvPatchField.H"
#include "volMesh.H"
#include "deviceVolFieldsFwd.H"

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

namespace Foam
{

class deviceTurbulenceModel;

/*---------------------------------------------------------------------------*\
             Class deviceNutWallFunction Declaration
\*---------------------------------------------------------------------------*/

class deviceNutWallFunction
:
    public deviceFixedValuePatchField<scalar>
{
protected:

    // Protected Data

        //- Name of velocity field
        //  Default is null (not specified) in which case the velocity is
        //  retrieved from the turbulence model
        word UName_;

        //- Wall-function coefficients
        wallFunctionCoefficients wallCoeffs_;

        // Pointer to the turbulence model
        deviceTurbulenceModel* turbModel_;

    // Protected Member Functions

        //- Helper to return the velocity field either from the turbulence
        //- model (default) or the mesh database
        virtual const deviceVolVectorField& U(const deviceTurbulenceModel& turb) const;

        //- Check the type of the patch
        virtual void checkType();

        //- Calculate the turbulent viscosity
        virtual tmp<deviceField<scalar>> calcNut() const = 0;

        //- Write local wall function variables
        void writeLocalEntries(Ostream&) const;


public:

    //- Runtime type information
    TypeName("nutWallFunction");


    // Constructors

        //- Construct from patch and internal field
        deviceNutWallFunction
        (
            const devicePatch& boundaryMeshPatch,
            const deviceField<scalar>& internalField,
            const deviceMesh& mesh,
            const word& type = "unknown",
            const scalar* srcData = nullptr
        );

        //- Construct from patch and internal field
        deviceNutWallFunction
        (
            const devicePatch& boundaryMeshPatch,
            const deviceField<scalar>& internalField,
            const deviceMesh& mesh,
            const word& type,
            const scalar value
        );

        //- Construct from patch, internal field and dictionary
        /* deviceNutWallFunction
        (
            const devicePatch& boundaryMeshPatch,
            const deviceField<scalar>& internalField,
            const deviceMesh& mesh,
            const dictionary& dict
        ); */

        //- Construct by mapping given
        //- deviceNutWallFunction
        //- onto a new patch
        /* deviceNutWallFunction
        (
            const deviceNutWallFunction& patchField,
            const devicePatch& boundaryMeshPatch,
            const deviceField<scalar>& internalField,
            const deviceMesh& mesh,
            const fvPatchFieldMapper& mapper
        ); */

        //- Construct as copy
        deviceNutWallFunction
        (
            const deviceNutWallFunction&
        );

        //- Construct as copy setting internal field reference
        /* deviceNutWallFunction
        (
            const deviceNutWallFunction& wfpsf,
            const deviceField<scalar>& internalField,
            const deviceMesh& mesh
        ); */

        // No clone methods - abstract class


    // Member Functions

        //- Return the nut patchField for the given wall patch
        static const deviceNutWallFunction& nutw
        (
            const deviceTurbulenceModel& turbModel,
            const label patchi
        );

        //- Calculate and return the yPlus at the boundary
        //  yPlus is the first-cell-centre height from boundary in wall units
        // virtual tmp<deviceField<scalar>> yPlus() const = 0;

        //- Return wallFunctionCoefficients
        inline const wallFunctionCoefficients& wallCoeffs() const noexcept
        {
            return wallCoeffs_;
        }

        deviceTurbulenceModel*& turbModelPtr()
        {
            return turbModel_;
        }

        const deviceTurbulenceModel& turbModel() const
        {
            return *turbModel_;
        }

        // Evaluation

            //- Update the coefficients associated with the patch field
            virtual void updateCoeffs();


        // I-O

            //- Write
            // virtual void write(Ostream&) const;
};


// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

} // End namespace Foam

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

#endif

// ************************************************************************* //

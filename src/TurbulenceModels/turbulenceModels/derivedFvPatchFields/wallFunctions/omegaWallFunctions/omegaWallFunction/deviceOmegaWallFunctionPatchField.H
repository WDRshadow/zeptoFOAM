/*---------------------------------------------------------------------------*\
    Copyright (C) 2011-2016 OpenFOAM Foundation
    Copyright (C) 2019-2022 OpenCFD Ltd.
    Copyright (C) 2023-2024 CINECA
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
    Foam::deviceOmegaWallFunctionPatchField

Group
    grpWallFunctions

Description
    This boundary condition provides a wall function for the specific
    dissipation rate (i.e. \c omega) and the turbulent kinetic energy
    production contribution (i.e. \c G) for low- and high-Reynolds number
    applications.

Usage
    Example of the boundary condition specification:
    \verbatim
    <patchName>
    {
        // Mandatory entries
        type            omegaWallFunction;

        // Optional entries
        beta1           0.075;

        // Inherited entries
        ...
    }
    \endverbatim

    \table
      Property  | Description                     | Type   | Reqd | Deflt
      type      | Type name: omegaWallFunction    | word   | yes  | -
      beta1     | Model coefficient               | scalar | no   | 0.075
    \endtable

    The inherited entries are elaborated in:
      - \link wallFunctionCoefficients.H \endlink
      - \link wallFunctionBlenders.H \endlink

SourceFiles
    deviceOmegaWallFunctionPatchField.C

\*---------------------------------------------------------------------------*/

#ifndef deviceOmegaWallFunctionPatchField_H
#define deviceOmegaWallFunctionPatchField_H

#include "deviceFixedValuePatchField.H"
#include "deviceturbulenceModel.H"
#include "wallFunctionCoefficients.H"
#include "wallFunctionBlenders.H"
#include "deviceOmegaWallFunctionExecutor.H"

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

namespace Foam
{

class turbulenceModel;

/*---------------------------------------------------------------------------*\
             Class deviceOmegaWallFunctionPatchField Declaration
\*---------------------------------------------------------------------------*/

class deviceOmegaWallFunctionPatchField
:
    public deviceFixedValuePatchField<scalar>,
    private wallFunctionBlenders
{
protected:

    // Protected Data

        //- Executor associated with deviceOmegaWallFunction. (CPU, GPU, openMP, etc.)
        static deviceOmegaWallFunctionExecutor exec_;

        //- Tolerance used in weighted calculations
        static scalar tolerance_;

        //- Initialised flag
        bool initialised_;

        //- Master patch ID
        label master_;

        //- beta1 coefficient
        scalar beta1_;

        //- Wall-function coefficients
        wallFunctionCoefficients wallCoeffs_;

        //- Local copy of turbulence G field
        deviceField<scalar> G_;

        //- Local copy of turbulence omega field
        deviceField<scalar> omega_;

        //- List of averaging corner weights
        List<deviceField<scalar>> cornerWeights_;


    // Protected Member Functions

        //- Set the master patch - master is responsible for updating all
        //- wall function patches
        virtual void setMaster();

        //- Create the averaging weights for cells which are bounded by
        //- multiple wall function faces
        virtual void createAveragingWeights();

        //- Helper function to return non-const access to an omega patch
        virtual deviceOmegaWallFunctionPatchField& omegaPatch
        (
            const label patchi
        );

        //- Main driver to calculate the turbulence fields
        virtual void calculateTurbulenceFields
        (
            const deviceturbulenceModel& turbModel,
            deviceField<scalar>& G0,
            deviceField<scalar>& omega0
        );

        //- Calculate the omega and G
        virtual void calculate
        (
            const deviceturbulenceModel& turbModel,
            const deviceField<scalar>& cornerWeights,
            const deviceOmegaWallFunctionPatchField& patch,
            deviceField<scalar>& G0,
            deviceField<scalar>& omega0
        );

        //- Return non-const access to the master patch ID
        virtual label& master()
        {
            return master_;
        }

/* ----- INIZIO COMMENTO -----

        //- Write local wall function variables
        void writeLocalEntries(Ostream&) const;

----- FINE COMMENTO ----- */

public:

    //- Runtime type information
    TypeName("omegaWallFunction");


    // Constructors

        //- Construct from patch and internal field
        deviceOmegaWallFunctionPatchField
        (
            const devicePatch& boundaryMeshPatch,
            const deviceField<scalar>& internalField,
            const deviceMesh& mesh,
            const word& type,
            const scalar* srcData
        );

	//- Construct from patch and internal field
        deviceOmegaWallFunctionPatchField
        (
            const devicePatch& boundaryMeshPatch,
            const deviceField<scalar>& internalField,
            const deviceMesh& mesh,
            const word& type,
	        const dictionary& dict,
            const scalar* srcData
        );

        //- Construct from patch and internal field
        deviceOmegaWallFunctionPatchField
        (
            const devicePatch& boundaryMeshPatch,
            const deviceField<scalar>& internalField,
            const deviceMesh& mesh,
            const word& type,
            const scalar value
        );

        //- Construct from patch, internal field and dictionary
        /*deviceOmegaWallFunctionPatchField
        (
            const fvPatch&,
            const DimensionedField<scalar, volMesh>&,
            const dictionary&
        );*/

        //- Construct by mapping given
        //- deviceOmegaWallFunctionPatchField
        //- onto a new patch
        /*deviceOmegaWallFunctionPatchField
        (
            const deviceOmegaWallFunctionPatchField&,
            const fvPatch&,
            const DimensionedField<scalar, volMesh>&,
            const fvPatchFieldMapper&
        );*/

        //- Construct as copy
        deviceOmegaWallFunctionPatchField
        (
            const deviceOmegaWallFunctionPatchField&
        );

        //- Construct and return a clone
        virtual tmp<devicePatchField<scalar>> clone() const
        {
            return tmp<devicePatchField<scalar>>
            (
                new deviceOmegaWallFunctionPatchField(*this)
            );
        }

        //- Construct as copy setting internal field reference
        /*deviceOmegaWallFunctionPatchField
        (
            const deviceOmegaWallFunctionPatchField&,
            const DimensionedField<scalar, volMesh>&
        );*/

        //- Construct and return a clone setting internal field reference
        /*virtual tmp<fvPatchScalarField> clone
        (
            const DimensionedField<scalar, volMesh>& iF
        ) const
        {
            return tmp<fvPatchScalarField>
            (
                new deviceOmegaWallFunctionPatchField(*this, iF)
            );
        }*/

    //- Destructor
    virtual ~deviceOmegaWallFunctionPatchField() = default;


    // Member Functions

        // Access

            //- Return non-const access to the master's G field
            deviceField<scalar>& G(bool init = false);

            //- Return non-const access to the master's omega field
            deviceField<scalar>& omega(bool init = false);

        // Evaluation

            //- Update the coefficients associated with the patch field
            virtual void updateCoeffs();

            //- Update the coefficients associated with the patch field
            virtual void updateWeightedCoeffs(const deviceField<scalar>& weights);

            //- Manipulate matrix
            virtual void manipulateMatrix(deviceFvMatrix<scalar>& matrix);

            //- Manipulate matrix with given weights
            /*virtual void manipulateMatrix
            (
                deviceFvMatrix<scalar>& matrix,
                const deviceField<scalar>& weights
            );*/

        // I-O

            //- Write
            // virtual void write(Ostream&) const;
};


// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

} // End namespace Foam

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

#endif

// ************************************************************************* //

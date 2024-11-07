/*---------------------------------------------------------------------------*\
-------------------------------------------------------------------------------
    Copyright (C) 2023-2024 CINECA
    Copyright (C) 2011-2016 OpenFOAM Foundation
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
    class deviceCoupledPatchField

Description
    Device abstract base class for coupled patches.

SourceFiles
    deviceCoupledPatchField.H
    deviceCoupledPatchField.C

*/

#include "devicePatch.H"
#include "devicePatchField.H"
#include "deviceLduInterfaceField.H"
#include "deviceField.H"

#ifndef device_Coupled_Patch_Field_H
#define device_Coupled_Patch_Field_H

namespace Foam
{

// Forward Declarations
template <typename T>
class deviceLduInterfaceField;

/*---------------------------------------------------------------------------*\
              Class deviceCoupledPatchField Declaration
\*---------------------------------------------------------------------------*/

template <typename T>
class deviceCoupledPatchField
:
    public deviceLduInterfaceField<T>,
    public devicePatchField<T>
{
public:

    // Construct a specific field boundary definition by explicitly
    // passing all the needed data.
    deviceCoupledPatchField
    (
        const devicePatch&    boundaryMeshPatch,
        const deviceField<T>& internalField,
        const deviceMesh& mesh,
        const word&           type = "unknown",
        const T* srcData = nullptr
    );

    // Construct a specific field boundary definition by explicitly
    // passing all the needed data.
    deviceCoupledPatchField
    (
        const devicePatch&    boundaryMeshPatch,
        const deviceField<T>& internalField,
        const deviceMesh& mesh,
        const word& type,
	const dictionary& dict,
        const T* srcData
    );

    // Initialize a field boundary patch. This constructor assumes
    // that the boundary condition does not need internal states.
    deviceCoupledPatchField
    (
        const devicePatch&    boundaryMeshPatch,
        const deviceField<T>& internalField,
        const deviceMesh& mesh,
        const word&           type,
        const  T               value
    );


    //// Default destructor for the class
    //virtual ~deviceCoupledPatchField() = default;


// Member functions
    // Access

        //- Return true if this patch field is derived from
        //  deviceCoupledFvPatchField<Type>.
        virtual bool coupled() const
        {
            return true;
        }

        //- Return neighbour field of internal field
        virtual tmp<deviceField<T>> patchNeighbourField() const = 0;
    // Evaluation functions

        //- Return the matrix diagonal coefficients corresponding to the
        //  evaluation of the gradient of this patchField
        virtual tmp<deviceField<T>> gradientInternalCoeffs
        (
            const deviceField<Foam::scalar>& deltaCoeffs
        ) const;

        //- Return the matrix diagonal coefficients corresponding to the
        //  evaluation of the gradient of this patchField
        virtual tmp<deviceField<T>> gradientInternalCoeffs() const;

        //- Return the matrix source coefficients corresponding to the
        //  evaluation of the gradient of this patchField
        virtual tmp<deviceField<T>> gradientBoundaryCoeffs
        (
            const deviceField<Foam::scalar>& deltaCoeffs
        ) const;

        //- Return the matrix source coefficients corresponding to the
        //  evaluation of the gradient of this patchField
        virtual tmp<deviceField<T>>  gradientBoundaryCoeffs() const;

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

        // Coupled interface functionality

            //- Update result field based on interface functionality
            virtual void updateInterfaceMatrix
            (
                deviceField<scalar>& result,
                const bool add,
                //const lduAddressing& lduAddr,
                const label patchi,
                const deviceField<scalar>& psiInternal,
                const deviceField<scalar>& coeffs,
                const direction,
                const Pstream::commsTypes commsType
            ) const = 0;

            //- Update result field based on interface functionality
            virtual void updateInterfaceMatrix
            (
                deviceField<T>&,
                const bool add,
                //const lduAddressing& lduAddr,
                const label patchi,
                const deviceField<T>&,
                const deviceField<scalar>&,
                const Pstream::commsTypes commsType
            ) const = 0;

};

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

} // End namespace Foam

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

#endif

// ************************************************************************* //

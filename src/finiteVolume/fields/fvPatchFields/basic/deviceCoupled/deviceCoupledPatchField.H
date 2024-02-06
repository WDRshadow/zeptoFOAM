/*---------------------------------------------------------------------------*\
  =========                 |
  \\      /  F ield         | OpenFOAM: The Open Source CFD Toolbox
   \\    /   O peration     |
    \\  /    A nd           | www.openfoam.com
     \\/     M anipulation  |
-------------------------------------------------------------------------------
    Copyright (C) 2011-2016 OpenFOAM Foundation
    Copyright (C) 2017-2022 OpenCFD Ltd.
    Copyright (C) 2022-2023 Cineca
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
    class deviceCoupledPatchField

Description
    Device abstract base class for coupled patches.

SourceFiles
    deviceCoupledPatchField.H
    deviceCoupledPatchField.C

*/

#include "devicePatch.H"
#include "devicePatchField.H"
//#include "deviceSurfaceField.H"
#ifdef have_cuda
#include "cudaField.H"
#else
#include "cpuField.H"
#endif

#ifndef device_Coupled_Patch_Field_H
#define device_Coupled_Patch_Field_H

namespace Foam
{


/*---------------------------------------------------------------------------*\
              Class deviceCoupledPatchField Declaration
\*---------------------------------------------------------------------------*/

template <template<class> class deviceField, typename T>
class deviceCoupledPatchField
:
    public devicePatchField<deviceField, T>
{

private:
   //- Update index used so that updateInterfaceMatrix is called only once
   //- during the construction of the matrix
   mutable bool updatedMatrix_;

public:

    // Construct a specific field boundary definition by explicitly
    // passing all the needed data.
    deviceCoupledPatchField
    (
        const devicePatch&    boundaryMeshPatch,
        const deviceField<T>& internalField,
        const deviceMesh<deviceField>& mesh,
        const word&           type = "unknown",
              T*              srcData = nullptr
    );

    // Initialize a field boundary patch. This constructor assumes
    // that the boundary condition does not need internal states.
    deviceCoupledPatchField
    (
        const devicePatch&    boundaryMeshPatch,
        const deviceField<T>& internalField,
        const deviceMesh<deviceField>& mesh,
        const word&           type,
              T               value
    );

    // Default destructor for the class
    ~deviceCoupledPatchField();


// Member functions

    // Coupled Interface
    // TODO: temporarely setting these function here. After checking that
    //       processor exchange works, all the interface parent class can be
    //		 defined (deviceLduInterfaceField,lduInterfaceField)

        //- Are all (receive) data available?
        virtual bool ready() const
        {
            return true;
        }

        //- Whether matrix has been updated
        bool updatedMatrix() const noexcept
        {
            return updatedMatrix_;
        }

        //- Set matrix as update-to-date, return the previous value
        bool updatedMatrix(bool flag) const noexcept
        {
            bool old(updatedMatrix_);
            updatedMatrix_ = flag;
            return old;
        }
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


 //   //- Evaluate the patch field, sets updated() to false
 //   virtual void evaluate
 //   (
 //       // const Pstream::commsTypes commsType =
 //       //     Pstream::commsTypes::blocking
 //   );

};

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

} // End namespace Foam

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

#endif

// ************************************************************************* //

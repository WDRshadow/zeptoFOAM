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
    class deviceProcessorPatchField

Description
    This boundary condition enables processor communication across patches.

SourceFiles
    deviceProcessorPatchField.H
    deviceProcessorPatchField.C

*/

#include "devicePatch.H"
#include "deviceTransform.H"
#include "deviceProcessorPatch.H"
#include "deviceCoupledPatchField.H"
#include "deviceProcessorLduInterfaceField.H"
#include "deviceField.H"
#include "deviceProcessorPatchFieldExecutor.H"


#ifndef device_Processor_Patch_Field_H
#define device_Processor_Patch_Field_H

namespace Foam
{

// Forward Declarations
template <typename T>
class deviceCoupledPatchField;

/*---------------------------------------------------------------------------*\
              Class deviceProcessorPatchField Declaration
\*---------------------------------------------------------------------------*/

template <typename T>
class deviceProcessorPatchField
:
    public deviceCoupledPatchField<T>,
    public deviceProcessorLduInterfaceField
{

private:
    // Private Data

        // Executor associated with deviceProcessorPatchField. (CPU, GPU, openMP, etc.)
            static deviceProcessorPatchFieldExecutor exec_;

        //- Local reference cast into the processor patch
            const deviceProcessorPatch& procPatch_;

        // Sending and receiving

            //- Current (non-blocking) send request
            mutable label sendRequest_;

            //- Current (non-blocking) recv request
            mutable label recvRequest_;

            //- Send buffer.
            mutable deviceField<T> sendBuf_;

            //- Receive buffer.
            mutable deviceField<T> recvBuf_;

            //- Scalar send buffer
            mutable deviceField<scalar> scalarSendBuf_;

            //- Scalar recv buffer
            mutable deviceField<scalar> scalarRecvBuf_;

            //- Face transformation tensor
            mutable deviceField<tensor> forwardT_;

            //- Neighbour-cell transformation tensor
            mutable deviceField<tensor> reverseT_;

            //- delta
            mutable deviceField<vector> delta_;
    // Private Member Functions

        //- Receive and send requests have both completed
        virtual bool all_ready() const;

public:

    TypeName("processor");

    // Construct a specific field boundary definition by explicitly
    // passing all the needed data.
    deviceProcessorPatchField
    (
        const devicePatch&    boundaryMeshPatch,
        const deviceField<T>& internalField,
        const deviceMesh& mesh,
        const word&           type = "unknown",
        const T* srcData = nullptr
    );

    // Construct a specific field boundary definition by explicitly
    // passing all the needed data.
    deviceProcessorPatchField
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
    deviceProcessorPatchField
    (
        const devicePatch&    boundaryMeshPatch,
        const deviceField<T>& internalField,
        const deviceMesh& mesh,
        const word&           type,
        const  T               value
    );

    // Default destructor for the class
    ~deviceProcessorPatchField() = default;

    // Member Functions

    // Coupling

        //- The patch field is coupled if running in parallel
        virtual bool isCoupled() const { return UPstream::parRun(); }

        //- Are all (receive) data available?
        virtual bool ready() const;

        //- Return neighbour field given internal field
        virtual tmp<deviceField<T>> patchNeighbourField() const;

    // Evaluating

        //- Initialise the evaluation of the patch field
        virtual void initEvaluate(const Pstream::commsTypes commsType);

        //- Evaluate the patch field
        virtual void evaluate(const Pstream::commsTypes commsType);
//
        //- Return patch-normal gradient
        virtual tmp<deviceField<T>> snGrad
        (
            const deviceField<scalar>& deltaCoeffs
        ) const;
//
//
        // Coupled interface functionality

            //- Initialise neighbour matrix update
            virtual void initInterfaceMatrixUpdate
            (
                deviceField<scalar>& result,
                const bool add,
                //const lduAddressing& lduAddr,
                const label patchi,
                const deviceField<scalar>& psiInternal,
                const deviceField<scalar>& coeffs,
                const direction cmpt,
                const Pstream::commsTypes commsType
            ) const;

            //- Update result field based on interface functionality
            virtual void updateInterfaceMatrix
            (
                deviceField<scalar>& result,
                const bool add,
                //const lduAddressing& lduAddr,
                const label patchi,
                const deviceField<scalar>& psiInternal,
                const deviceField<scalar>& coeffs,
                const direction cmpt,
                const Pstream::commsTypes commsType
            ) const;

            //- Initialise neighbour matrix update
            virtual void initInterfaceMatrixUpdate
            (
                deviceField<T>& result,
                const bool add,
                //const lduAddressing& lduAddr,
                const label patchi,
                const deviceField<T>& psiInternal,
                const deviceField<scalar>& coeffs,
                const Pstream::commsTypes commsType
            ) const;

            //- Update result field based on interface functionality
            virtual void updateInterfaceMatrix
            (
                deviceField<T>& result,
                const bool add,
                //const lduAddressing& lduAddr,
                const label patchi,
                const deviceField<T>& psiInternal,
                const deviceField<scalar>& coeffs,
                const Pstream::commsTypes commsType
            ) const;


    // Processor coupled interface functions

        //- Return communicator used for communication
        virtual label comm() const
        {
            return procPatch_.comm();
        }

        //- Return processor number
        virtual int myProcNo() const
        {
            return procPatch_.myProcNo();
        }

        //- Return neighbour processor number
        virtual int neighbProcNo() const
        {
            return procPatch_.neighbProcNo();
        }

        //- Does the patch field perform the transformation
        virtual bool doTransform() const
        {
            return (pTraits<T>::rank && !procPatch_.parallel());
        }

        //- Return face transformation tensor
        virtual const deviceField<tensor>& forwardT() const
        {
            //Assuming fixed mesh, we can copy the transformation tensor from the original patch
            if (forwardT_.size() < 1)
            {
                const tensorField& originalFT= procPatch_.origPatch().forwardT();
                tmp<tensorField> tfld
                (
                    new tensorField(originalFT)
                );
                forwardT_ = deviceField<tensor>(tfld.ref().size(), reinterpret_cast<tensor*>(tfld.ref().data()));
            }
            return forwardT_;
        }

        //- Return reverse face transformation tensor
        virtual const deviceField<tensor>& reverseT() const
        {
            //Assuming fixed mesh, we can copy the transformation tensor from the original patch
            if (reverseT_.size() < 1)
            {
                const tensorField& originalRT= procPatch_.origPatch().reverseT();
                tmp<tensorField> tfld
                (
                    new tensorField(originalRT)
                );
                reverseT_ = deviceField<tensor>(tfld.ref().size(), reinterpret_cast<tensor*>(tfld.ref().data()));
            }
            return reverseT_;
        }

        //- Return rank of component for transform
        virtual int rank() const
        {
            return pTraits<T>::rank;
        }
};

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

} // End namespace Foam

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

#endif

// ************************************************************************* //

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
    class devicePatchField

Description
    Base class to update the boundary conditions of a field.

SourceFiles
    devicePatchField.H
    devicePatchField.C

*/

#include "devicePatch.H"
#include "deviceField.H"
#include "devicePatchFieldExecutor.H"

#ifndef device_Patch_Field_H
#define device_Patch_Field_H

namespace Foam
{

// Forward Declarations
class deviceMesh;

template<class Type>
class deviceFvMatrix;

/*---------------------------------------------------------------------------*\
              Class devicePatchField Declaration
\*---------------------------------------------------------------------------*/

template <typename T>
class devicePatchField
:
    public deviceField<T>
{

private:

    // Executor associated with devicePatchField. (CPU, GPU, openMP, etc.)
    static devicePatchFieldExecutor exec_;

    // Pointer to the geometric description of the patch.
    // It has to be a pointer, in this way it can change if the boundary geometry changes
    devicePatch* patch_;

    //- Update index used so that updateCoeffs is called only once during
    //- the construction of the matrix
    bool updated_;

    //- Update index used so that manipulateMatrix is called only once
    //- during the construction of the matrix
    bool manipulatedMatrix_;

    // Name of the field
    const deviceField<T>& internalField_;

    // Reference to the mesh
    const deviceMesh& mesh_;

    // Type of the boundary condition
    word type_;

    // Number of field components
    label nComp_;

protected:

    //- Assign the patch field from the internal field
    void extrapolateInternal();

public:

    // Constructors
    // Construct a specific field boundary definition
    // by explicitly passing all the needed data.
    devicePatchField
    (
        const devicePatch&    patch,
        const deviceField<T>& internalField,
        const deviceMesh& mesh,
        const word&           type,
        const T* srcData
    );

    // Constructors
    // Construct a specific field boundary definition
    // by explicitly passing all the needed data.
    devicePatchField
    (
        const devicePatch&    patch,
        const deviceField<T>& internalField,
        const deviceMesh& mesh,
        const word& type,
	const dictionary& dict,
        const T* srcData
    );

    // Initialize a field boundary patch. This constructor assumes
    // that the boundary condition does not need internal states.
    devicePatchField
    (
        const devicePatch&    patch,
        const deviceField<T>& internalField,
        const deviceMesh& mesh,
        const word&           type,
        const  T               value
    );

    // Field boundary patch copy constructor
    devicePatchField
    (
        const devicePatchField<T>& patchField
    );

    // Default destructor for the class
    virtual ~devicePatchField() = default;
    
    declareRunTimeSelectionTable
    (
        tmp,
        devicePatchField,
        word,
        (
	    const devicePatch&    patch,
            const deviceField<T>& internalField,
            const deviceMesh& mesh,
            const word&           patchFieldType,
	    const T* srcData
        ),
        (
            patch,
	    internalField,
	    mesh,
	    patchFieldType,
	    srcData
	)
    );

    declareRunTimeSelectionTable
    (
        tmp,
        devicePatchField,
        word2,
        (
            const devicePatch&    patch,
            const deviceField<T>& internalField,
            const deviceMesh& mesh,
            const word&           patchFieldType,
            const T value
        ),
        (
            patch,
            internalField,
            mesh,
            patchFieldType,
            value
        )
    );

    declareRunTimeSelectionTable
    (
        tmp,
        devicePatchField,
        word3,
        (
            const devicePatch&    patch,
            const deviceField<T>& internalField,
            const deviceMesh& mesh,
            const word& patchFieldType,
	    const dictionary& dict,
            const T* srcData
	),
        (
            patch,
            internalField,
            mesh,
            patchFieldType,
	    dict,
            srcData
        )
    );

    // Selectors

    //- Return a pointer to a new devicePatchField with data source
    static tmp<devicePatchField<T>> New
    (
        const word&           patchFieldType,
        const deviceField<T>& internalField,
        const deviceMesh& mesh,
        const devicePatch&    patch,
        const T* srcData
    );

    //- Return a pointer to a new devicePatchField with data source and a dict
    static tmp<devicePatchField<T>> New
    (
        const dictionary&           dict,
        const deviceField<T>& internalField,
        const deviceMesh& mesh,
        const devicePatch&    patch,
        const T* srcData
    );

    //- Return a pointer to a new devicePatchField with constant value
    static tmp<devicePatchField<T>> New
    (
        const word&           patchFieldType,
        const deviceField<T>& internalField,
        const deviceMesh& mesh,
        const devicePatch&    patch,
        const T               value
    );

    // Member functions

    // Attributes

    //- True if the value of the patch field is altered by assignment
    virtual bool assignable() const
    {
        return true;
    }

    //- True if the patch field fixes a value.
    //  Needed to check if a level has to be specified while solving
    //  Poissons equations.
    virtual bool fixesValue() const
    {
        return false;
    }

    // Return true if the patch is coupled with other sub-domains
    virtual bool coupled() const
    {
        return false;
    }

    //-

    //- Set updated state
    void setUpdated(bool state) noexcept
    {
        updated_ = state;
    }

    //- Set matrix manipulated state
    void setManipulated(bool state) noexcept
    {
        manipulatedMatrix_ = state;
    }

    //- True if the boundary condition has already been updated
    bool updated() const noexcept
    {
        return updated_;
    }

    //- True if the matrix has already been manipulated
    bool manipulatedMatrix() const noexcept
    {
        return manipulatedMatrix_;
    }

    // Returns the number of components in the field
    // where to apply the boundary conditions
    label nComp() const
    {
        return nComp_;
    };

    // Return reference to internal field
    const deviceField<T>& internalField() const
    {
        return internalField_;
    }

    //- Return internal field next to patch
    virtual tmp<deviceField<T>> patchInternalField() const;

    //- Return internal field next to patch and store it in pfld
    virtual void patchInternalField(deviceField<T>& pfld) const;

    //- Return internal field next to patch and store it in pfld
    virtual void patchInternalField
    (
        const deviceField<T>& internalField,
        deviceField<T>& pfld
    ) const;

    //- Return patchField on the opposite patch of a coupled patch
    virtual tmp<deviceField<T>> patchNeighbourField() const
    {
        NotImplemented;
        return *this;
    }

    // Return reference to the mesh
    const deviceMesh& mesh() const
    {
        return mesh_;
    }

    // Name of the boundary patch
    const word& name() const
    {
        return patch_->name();
    }

    // A Mesh Boundary Patch object that allows to access
    // the geometrical description of the boundary condition
    const devicePatch& patch() const
    {
        return *patch_;
    }

    // Return the type of the boundary conditions.
    const word& type() const
    {
        return type_;
    }

    // Kind of the patch
    const word& meshPatchType() const
    {
        return patch_->type();
    }

    // Lower index in the patch
    const label& begin() const
    {
        return patch_->begin();
    }

    // Higher index in the patch
    const label& end() const
    {
        return patch_->end();
    }

    // Number of faces in the current boundary patch
    label size() const
    {
        return patch_->size();
    }

    //- Return the matrix diagonal coefficients corresponding to the
    //  evaluation of the value of this patchField with given weights
    virtual tmp<deviceField<T>> valueInternalCoeffs
    (
        const tmp<deviceField<scalar>>&
    ) const = 0;

    //- Return the matrix source coefficients corresponding to the
    //  evaluation of the value of this patchField with given weights
    virtual tmp<deviceField<T>> valueBoundaryCoeffs
    (
        const tmp<deviceField<scalar>>&
    ) const = 0;

    //- Return the matrix diagonal coefficients corresponding to the
    //  evaluation of the gradient of this patchField
    virtual tmp<deviceField<T>> gradientInternalCoeffs() const = 0;

    //- Return the matrix diagonal coefficients corresponding to the
    //  evaluation of the gradient of this patchField
    virtual tmp<deviceField<T>> gradientInternalCoeffs
    (
        const deviceField<Foam::scalar>& deltaCoeffs
    ) const
    {
        NotImplemented;
        return *this;
    };

    //- Return the matrix source coefficients corresponding to the
    //  evaluation of the gradient of this patchField
    virtual tmp<deviceField<T>> gradientBoundaryCoeffs() const = 0;

    //- Return the matrix source coefficients corresponding to the
    //  evaluation of the gradient of this patchField
    virtual tmp<deviceField<T>> gradientBoundaryCoeffs
    (
        const deviceField<Foam::scalar>& deltaCoeffs
    ) const
    {
        NotImplemented;
        return *this;
    };

    //- Return patch-normal gradient
    virtual tmp<deviceField<T>> snGrad() const;

    //- Return patch-normal gradient for coupled-patches
    //  using the deltaCoeffs provided
    virtual tmp<deviceField<T>> snGrad
    (
        const deviceField<scalar>& deltaCoeffs
    ) const
    {
        NotImplemented;
        return tmp<deviceField<T>>(*this);
    }

    //- Update the coefficients associated with the patch field
    //  Sets Updated to true
    virtual void updateCoeffs();

    //- Evaluate the patch field, sets updated() to false
    virtual void evaluate
    (
         const Pstream::commsTypes commsType =
             Pstream::commsTypes::blocking
    );

    //- Initialise the evaluation of the patch field
    virtual void initEvaluate
    (
        const Pstream::commsTypes commsType =
            Pstream::commsTypes::blocking
    )
    {}

    //- Manipulate matrix
    virtual void manipulateMatrix(deviceFvMatrix<T>& matrix)
    {
        setManipulated(true);
    };


    // Member Operators

        //- Copies data from one patch to another already initialized
        virtual void operator=(const devicePatchField<T>& fld);

        //- Copies data from one patch to another already initialized
        virtual void operator=(const deviceField<T>& fld);

        //- Copies data from one field to another already initialized
        virtual void operator=(const tmp<deviceField<T>>& tfld);

        //- Copies a constant value to the whole patch
        virtual void operator=(const T& value);

        // Force an assignment irrespective of form of patch
        virtual void operator==(const deviceField<T>&);
};


// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

} // End namespace Foam


// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

#endif

// ************************************************************************* //

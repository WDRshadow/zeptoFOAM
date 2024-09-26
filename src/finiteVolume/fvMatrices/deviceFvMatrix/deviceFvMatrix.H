/*---------------------------------------------------------------------------*\
-------------------------------------------------------------------------------
    Copyright (C) 2023-2024 CINECA
    Copyright (C) 2011-2017 OpenFOAM Foundation
    Copyright (C) 2016-2023 OpenCFD Ltd.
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
    Foam::deviceFvMatrix

Description
    A special matrix type and solver, designed for finite volume
    solutions of scalar equations.
    Face addressing is used to make all matrix assembly
    and solution loops vectorise.

SourceFiles
    deviceFvMatrix.C

\*---------------------------------------------------------------------------*/

#ifndef Foam_deviceFvMatrix_H
#define Foam_deviceFvMatrix_H

#include "tmp.H"
#include "autoPtr.H"
#include "dimensionedTypes.H"
#include "zero.H"
#include "className.H"
#include "deviceGeometricField.H"
#include "devicelduMatrix.H"
#include "devicelduInterfaceField.H"
#include "FieldField.H"
#include "deviceFvMatrixExecutor.H"

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

namespace Foam
{

/*---------------------------------------------------------------------------*\
                           Class deviceFvMatrix Declaration
\*---------------------------------------------------------------------------*/

template<class Type>
class deviceFvMatrix
:
    public refCount,
    public devicelduMatrix
{
public:

    // Public Types

        //- Field type for face flux (for non-orthogonal correction)
        typedef
            deviceGeometricField<Type, fvsPatchField, surfaceMesh> faceFluxFieldType;

private:

    // Executor associated with deviceFvMatrix. (CPU, GPU, openMP, etc.)
    static deviceFvMatrixExecutor exec_;

    // Private Data

        //- Const reference to field
        //  Converted into a non-const reference at the point of solution.
        const deviceGeometricField<Type, fvPatchField, volMesh>& psi_;

        //- Source term
        deviceField<Type> source_;

        //- Boundary scalar field containing pseudo-matrix coeffs
        //- for internal cells
        FieldField<deviceField, Type> internalCoeffs_;

        //- Boundary scalar field containing pseudo-matrix coeffs
        //- for boundary cells
        FieldField<deviceField, Type> boundaryCoeffs_;

        //- Face flux field for non-orthogonal correction
        mutable faceFluxFieldType* faceFluxCorrectionPtr_;

protected:

    // Protected Member Functions

public:

    // Runtime information
    ClassName("deviceFvMatrix");

    // Constructors

        //- Construct given a field to solve for
        deviceFvMatrix
        (
            const deviceGeometricField<Type, fvPatchField, volMesh>& psi
        );

        //- Copy construct
        deviceFvMatrix(const deviceFvMatrix<Type>&);

        //- Copy/move construct from tmp<fvMatrix<Type>>
        deviceFvMatrix(const tmp<deviceFvMatrix<Type>>&);

        //- Construct and return a clone
        tmp<deviceFvMatrix<Type>> clone() const
        {
            return tmp<deviceFvMatrix<Type>>::New(*this);
        }


    //- Destructor
        virtual ~deviceFvMatrix();

    //- Member functions

        // Access

            const deviceGeometricField<Type, fvPatchField, volMesh>& psi() const
            {
                return psi_;
            };

            deviceGeometricField<Type, fvPatchField, volMesh>& psi()
            {

                return const_cast
                <
                    deviceGeometricField<Type, fvPatchField, volMesh>&
                >(psi_);
            };

            const deviceField<Type>& source() const
            {
                return source_;
            };

            deviceField<Type>& source()
            {
                return source_;
            };

            //- fvBoundary scalar field containing pseudo-matrix coeffs
            //- for internal cells
            const FieldField<deviceField, Type>& internalCoeffs() const noexcept
            {
                return internalCoeffs_;
            }

            //- fvBoundary scalar field containing pseudo-matrix coeffs
            //- for internal cells
            FieldField<deviceField, Type>& internalCoeffs() noexcept
            {
                return internalCoeffs_;
            }

            //- fvBoundary scalar field containing pseudo-matrix coeffs
            //- for boundary cells
            const FieldField<deviceField, Type>& boundaryCoeffs() const noexcept
            {
                return boundaryCoeffs_;
            }

            //- fvBoundary scalar field containing pseudo-matrix coeffs
            //- for boundary cells
            FieldField<deviceField, Type>& boundaryCoeffs() noexcept
            {
                return boundaryCoeffs_;
            }

            //- Declare return type of the faceFluxCorrectionPtr() function
            typedef deviceGeometricField<Type, fvsPatchField, surfaceMesh>
                *faceFluxFieldPtrType;

            //- Return pointer to face-flux non-orthogonal correction field
            faceFluxFieldPtrType& faceFluxCorrectionPtr() noexcept
            {
                return faceFluxCorrectionPtr_;
            }

        // Operations

            //- Set solution in given cells to the specified value
            //- and eliminate the corresponding equations from the matrix.
            /*void setValues
            (
                const deviceField<label>& cellLabels,
                const deviceField<Type>& values
            );*/

            void setValues(const devicePatchField<Type>& patchField);
            
            //- Set reference level for solution
            void setReference
            (
                const label celli,
                const Type& value,
                const bool forceReference = false
            );

            //  Solver controls read from dictionary
            SolverPerformance<Type> solve(const dictionary& solverControls);

            //- Solve returning the solution statistics.
            //  Uses \p name solver controls from fvSolution
            SolverPerformance<Type> solve(const word& name);

            //- Solve returning the solution statistics.
            //  Solver controls read from fvSolution
            SolverPerformance<Type> solve();

            //- Relax matrix (for steady-state solution).
            //  alpha = 1 : diagonally equal
            //  alpha < 1 : diagonally dominant
            //  alpha = 0 : do nothing
            //  Note: Requires positive diagonal.
            void relax(const scalar alpha);

            ////- Relax matrix (for steady-state solution).
            ////  alpha is read from controlDict
            void relax();

            //- Manipulate based on a boundary field
            void boundaryManipulate
            (
                deviceBoundaryField<Type, GeometricBoundaryField<Type, fvPatchField, volMesh>>& values
            );

            //- Return the matrix scalar diagonal
            tmp<deviceField<scalar>> D() const;

            //- Return the central coefficient
            tmp<deviceVolScalarField> A() const;

            //- Return the H operation source
            tmp<deviceGeometricField<Type, fvPatchField, volMesh>> H() const;

            //- Return H(1)
            tmp<deviceVolScalarField> H1() const;

            //- Return the face-flux field from the matrix
            tmp<deviceGeometricField<Type, fvsPatchField, surfaceMesh>> flux() const;

            //- Return the solver dictionary (from fvSolution) for \p name
            const dictionary& solverDict(const word& name) const;

            //- Return the solver dictionary taking into account finalIteration
            const dictionary& solverDict() const;


    // Matrix completion functionality

        void addBoundaryDiag
        (
            deviceField<scalar>& diag,
            const direction cmpt
        ) const;

        void addCmptAvBoundaryDiag(deviceField<scalar>& diag) const;

        //- Solve returning the solution statistics.
        void addBoundarySource
        (
            deviceField<Type>& source,
            const bool couples=true
        ) const;

     // Member Operators

        void operator+=(const deviceFvMatrix<Type>&);
        void operator+=(const tmp<deviceFvMatrix<Type>>&);

        void operator+=(const deviceGeometricField<Type, fvPatchField, volMesh>&);
        void operator+=
        (
            const tmp<deviceGeometricField<Type, fvPatchField, volMesh>>&
        );

        //- Inplace negate
        void negate();

        void operator-=(const deviceFvMatrix<Type>&);
        void operator-=(const tmp<deviceFvMatrix<Type>>&);
};

// * * * * * * * * * * * * * * * Global Functions  * * * * * * * * * * * * * //

//- Solve returning the solution statistics given convergence tolerance,
//- deleting temporary matrix after solution.
//  Uses solver controls from fvSolution
template<class Type>
SolverPerformance<Type> solve
(
    const tmp<deviceFvMatrix<Type>>&
);

template<class Type>
tmp<deviceFvMatrix<Type>> operator+
(
    const tmp<deviceFvMatrix<Type>>&,
    const tmp<deviceFvMatrix<Type>>&
);

template<class Type>
tmp<deviceFvMatrix<Type>> operator+
(
    const tmp<deviceFvMatrix<Type>>&,
    const tmp<deviceField<Type>>&
);

template<class Type>
tmp<deviceFvMatrix<Type>> operator+
(
    const tmp<deviceFvMatrix<Type>>&,
    const Type&
);

template<class Type>
tmp<deviceFvMatrix<Type>> operator-
(
    const tmp<deviceFvMatrix<Type>>&,
    const tmp<deviceFvMatrix<Type>>&
);

template<class Type>
tmp<deviceFvMatrix<Type>> operator-
(
    const tmp<deviceGeometricField<Type, fvPatchField, volMesh>>&,
    const tmp<deviceFvMatrix<Type>>&
);

template<class Type>
tmp<deviceFvMatrix<Type>> operator-
(
    const tmp<deviceField<Type>>&,
    const tmp<deviceFvMatrix<Type>>&
);

template<class Type>
tmp<deviceFvMatrix<Type>> operator==
(
    const tmp<deviceFvMatrix<Type>>&,
    const tmp<deviceGeometricField<Type, fvPatchField, volMesh>>&
);

template<class Type>
tmp<deviceFvMatrix<Type>> operator==
(
    const deviceFvMatrix<Type>&,
    const tmp<deviceGeometricField<Type, fvPatchField, volMesh>>&
);

template<class Type>
tmp<deviceFvMatrix<Type>> operator==
(
    const tmp<deviceFvMatrix<Type>>&,
    const tmp<deviceFvMatrix<Type>>&
);

#define defineDeviceFvMatrixSolve()                                            \
                                                                               \
template<>                                                                     \
solverPerformance deviceFvMatrix<scalar>::solve                                \
(                                                                              \
    const dictionary& solverControls                                           \
);                                                                             \

defineDeviceFvMatrixSolve();


// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

} // End namespace Foam

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

#ifdef NoRepository
    #include "deviceFvMatrix.C"
#endif

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

#endif

// ************************************************************************* //



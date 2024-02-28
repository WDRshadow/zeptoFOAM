/*---------------------------------------------------------------------------*\
  =========                 |
  \\      /  F ield         | OpenFOAM: The Open Source CFD Toolbox
   \\    /   O peration     |
    \\  /    A nd           | www.openfoam.com
     \\/     M anipulation  |
-------------------------------------------------------------------------------
    Copyright (C) 2011-2017 OpenFOAM Foundation
    Copyright (C) 2016-2023 OpenCFD Ltd.
    Copyright (C) 2023      Cineca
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
    Foam::devicelduMatrix

Description
    devicelduMatrix is a general matrix class in which the coefficients are
    stored as three arrays, one for the upper triangle, one for the
    lower triangle and a third for the diagonal.

    Addressing arrays must be supplied for the upper and lower triangles.

    It might be better if this class were organised as a hierarchy starting
    from an empty matrix, then deriving diagonal, symmetric and asymmetric
    matrices.

SourceFiles
    devicelduMatrix.H
    devicelduMatrix.C
    devicelduMatrices.C


\*---------------------------------------------------------------------------*/

#ifndef Foam_devicelduMatrix_H
#define Foam_devicelduMatrix_H

#include "solverPerformance.H"
#include "Enum.H"
#include "scalar.H"
#include "deviceMesh.H"
#include "FieldField.H"
#include "deviceProcessorPatchField.H"
#include "devicelduInterfaceField.H"

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

namespace Foam
{

// Forward Declarations
template<template<class> class deviceField>
class devicelduMatrix;

// Ostream& operator<<(Ostream&, const devicelduMatrix&);
// Ostream& operator<<(Ostream&, const InfoProxy<devicelduMatrix>&);


/*---------------------------------------------------------------------------*\
                           Class devicelduMatrix Declaration
\*---------------------------------------------------------------------------*/

template<template<class> class deviceField>
class devicelduMatrix
{
    // Private Data

        //- LDU mesh reference
        //const lduMesh& lduMesh_;
        // std::reference_wrapper<const lduMesh> lduMesh_;
        const deviceMesh<deviceField>& mesh_;

        //- Coefficients (not including interfaces)
        deviceField<Foam::scalar> *lowerPtr_, *diagPtr_, *upperPtr_;


public:

    // Public Types

        //- Enumerated matrix normalisation types
        /* enum class normTypes : char
        {
            NO_NORM,            //!< "none" norm (returns 1)
            DEFAULT_NORM,       //!< "default" norm (== L1_scaled)
            L1_SCALED_NORM,     //!< "L1_scaled" norm
        }; */

        //- Names for the normTypes
        // static const Enum<normTypes> normTypesNames_;

        //- Default maximum number of iterations for solvers (1000)
        // static constexpr const label defaultMaxIter = 1000;

        //- Default (absolute) tolerance (1e-6)
        // static const scalar defaultTolerance;

    // Static Data

        // Declare name of the class and its debug switch
        ClassName("devicelduMatrix");

    // Constructors

        //- Construct given an LDU addressed mesh.
        //  The coefficients are initially empty for subsequent setting.
        devicelduMatrix(const deviceMesh<deviceField>& mesh);

        //- Construct as copy
        devicelduMatrix(const devicelduMatrix& A);

        //- Construct as copy or re-use as specified.
        devicelduMatrix(devicelduMatrix& A, bool reuse);

        //- Construct given an LDU addressed mesh and an Istream
        //- from which the coefficients are read
        // devicelduMatrix(const lduMesh&, Istream&);


    //- Destructor
    ~devicelduMatrix();


    // Member Functions

        // Access to addressing

            //- Return the LDU mesh from which the addressing is obtained
            const deviceMesh<deviceField>& mesh() const noexcept
            {
                return mesh_;
            }

            /* //- Set the LDU mesh containing the addressing is obtained
            void setLduMesh(const lduMesh& m)
            {
                lduMesh_ = m;
            } */

            /* //- Return the LDU addressing
            const lduAddressing& lduAddr() const
            {
                return mesh().lduAddr();
            } */

            /* //- Return the patch evaluation schedule
            const lduSchedule& patchSchedule() const
            {
                return lduAddr().patchSchedule();
            } */


        // Access to coefficients

            deviceField<Foam::scalar>& lower();
            deviceField<Foam::scalar>& diag();
            deviceField<Foam::scalar>& upper();

            // Size with externally provided sizes (for constructing with 'fake'
            // mesh in GAMG)
                deviceField<Foam::scalar>& lower(const label size);
                deviceField<Foam::scalar>& diag(const label nCoeffs);
                deviceField<Foam::scalar>& upper(const label nCoeffs);


            const deviceField<Foam::scalar>& lower() const;
            const deviceField<Foam::scalar>& diag() const;
            const deviceField<Foam::scalar>& upper() const;

            bool hasDiag() const noexcept
            {
                return (diagPtr_);
            }

            bool hasUpper() const noexcept
            {
                return (upperPtr_);
            }

            bool hasLower() const noexcept
            {
                return (lowerPtr_);
            }

            bool diagonal() const noexcept
            {
                return (diagPtr_ && !lowerPtr_ && !upperPtr_);
            }

            bool symmetric() const noexcept
            {
                return (diagPtr_ && (!lowerPtr_ && upperPtr_));
            }

            bool asymmetric() const noexcept
            {
                return (diagPtr_ && lowerPtr_ && upperPtr_);
            }


        // Operations

            // void sumDiag();
            // void negSumDiag();

            // void sumMagOffDiag(scalarField& sumOff) const;

            //- Matrix multiplication with updated interfaces.
            void Amul
            (
                deviceField<scalar>&,
                const deviceField<scalar>&
            ) const;

            //- Matrix multiplication with updated interfaces.
            void Amul
            (
                deviceField<scalar>&,
                const deviceField<scalar>&,
                const FieldField<deviceField, scalar>&,
                const UPtrList<const devicelduInterfaceField<deviceField>>&,
                const direction cmpt
            ) const;

            //- Matrix transpose multiplication with updated interfaces.
            void Tmul
            (
                deviceField<scalar>&,
                const deviceField<scalar>&,
                const FieldField<deviceField, scalar>&,
                const UPtrList<const devicelduInterfaceField<deviceField>>&,
                const direction cmpt
            ) const;

            //- Matrix transpose multiplication with updated interfaces.
            void Tmul
            (
                deviceField<scalar>&,
                const deviceField<scalar>&
                /* const FieldField<Field, scalar>&,
                const UPtrList<const devicelduInterfaceField<deviceField>>&,
                const direction cmpt */
            ) const;

            //- Sum the coefficients on each row of the matrix
            void sumA
            (
                deviceField<scalar>& sumA
            ) const;

            //- Sum the coefficients on each row of the matrix
            void sumA
            (
                deviceField<scalar>& sumA,
                const FieldField<deviceField, scalar>&,
                const UPtrList<const devicelduInterfaceField<deviceField>>&
            ) const;

            /* void residual
            (
                solveScalarField& rA,
                const solveScalarField& psi,
                const scalarField& source,
                const FieldField<Field, scalar>& interfaceBouCoeffs,
                const lduInterfaceFieldPtrsList& interfaces,
                const direction cmpt
            ) const; */

            /* tmp<solveScalarField> residual
            (
                const solveScalarField& psi,
                const scalarField& source,
                const FieldField<Field, scalar>& interfaceBouCoeffs,
                const lduInterfaceFieldPtrsList& interfaces,
                const direction cmpt
            ) const; */


            //- Initialise the update of interfaced interfaces
            //- for matrix operations
            void initMatrixInterfaces
            (
                const bool add,
                const FieldField<deviceField, scalar>& interfaceCoeffs,
                const UPtrList<const devicelduInterfaceField<deviceField>>& interfaces,
                const deviceField<scalar>& psiif,
                deviceField<scalar>& result,
                const direction cmpt
            ) const;

            //- Update interfaced interfaces for matrix operations
            void updateMatrixInterfaces
            (
                const bool add,
                const FieldField<deviceField, scalar>& interfaceCoeffs,
                const UPtrList<const devicelduInterfaceField<deviceField>>& interfaces,
                const deviceField<scalar>& psiif,
                deviceField<scalar>& result,
                const direction cmpt,
                const label startRequest // starting request (for non-blocking)
            ) const;

            //- Set the residual field using an IOField on the object registry
            //- if it exists
            /* void setResidualField
            (
                const scalarField& residual,
                const word& fieldName,
                const bool initial
            ) const; */

            template<class Type>
            tmp<deviceField<Type>> H(const deviceField<Type>&) const;

            template<class Type>
            tmp<deviceField<Type>> H(const tmp<deviceField<Type>>&) const;

            // tmp<scalarField> H1() const;

            template<class Type>
            tmp<deviceField<Type>> faceH(const deviceField<Type>&) const;

            template<class Type>
            tmp<deviceField<Type>> faceH(const tmp<deviceField<Type>>&) const;


    // Info

        //- Return info proxy,
        //- used to print matrix information to a stream
        // InfoProxy<devicelduMatrix> info() const noexcept { return *this; }


    // Member Operators

        // void operator=(const devicelduMatrix&);

        // void negate();

        void operator+=(const devicelduMatrix&);
        void operator-=(const devicelduMatrix&);

        // void operator*=(const scalarField&);
        // void operator*=(scalar);


    // Ostream Operators

        // friend Ostream& operator<<(Ostream&, const devicelduMatrix&);
        // friend Ostream& operator<<(Ostream&, const InfoProxy<devicelduMatrix>&);



    //- Abstract base-class for devicelduMatrix solvers
    class solver
    {
        protected:

        // Protected Data

            word fieldName_;
            const devicelduMatrix<deviceField>& matrix_;
            const FieldField<deviceField, scalar>& interfaceBouCoeffs_;
            FieldField<deviceField, scalar> interfaceIntCoeffs_;
            UPtrList<const devicelduInterfaceField<deviceField>> interfaces_;

            //- Dictionary of solution controls
            dictionary controlDict_;

            //- Verbosity level for solver output statements
            int log_;

            //- Minimum number of iterations in the solver
            label minIter_;

            //- Maximum number of iterations in the solver
            label maxIter_;

            //- The normalisation type
            // devicelduMatrix::normTypes normType_;

            //- Final convergence tolerance
            scalar tolerance_;

            //- Convergence tolerance relative to the initial
            scalar relTol_;

            //- Profiling instrumentation
    //         profilingTrigger profiling_;

        // Protected Member Functions

            //- Read the control parameters from controlDict_
            virtual void readControls();


    public:

        //- Runtime type information
        virtual const word& type() const = 0;

        // Declare run-time constructor selection tables

            declareRunTimeSelectionTable
            (
                autoPtr,
                solver,
                symMatrix,
                (
                    const word& fieldName,
                    const devicelduMatrix& matrix,
                    const FieldField<deviceField, scalar>& interfaceBouCoeffs,
                    const FieldField<deviceField, scalar>& interfaceIntCoeffs,
                    const UPtrList<const devicelduInterfaceField<deviceField>>& interfaces,
                    const dictionary& solverControls
                ),
                (
                    fieldName,
                    matrix,
                    interfaceBouCoeffs,
                    interfaceIntCoeffs,
                    interfaces,
                    solverControls
                )
            );

            declareRunTimeSelectionTable
            (
                autoPtr,
                solver,
                asymMatrix,
                (
                    const word& fieldName,
                    const devicelduMatrix& matrix,
                    const FieldField<deviceField, scalar>& interfaceBouCoeffs,
                    const FieldField<deviceField, scalar>& interfaceIntCoeffs,
                    const UPtrList<const devicelduInterfaceField<deviceField>>& interfaces,
                    const dictionary& solverControls
                ),
                (
                    fieldName,
                    matrix,
                    interfaceBouCoeffs,
                    interfaceIntCoeffs,
                    interfaces,
                    solverControls
                )
            );

        // Constructors

            //- Construct solver for given field name, matrix etc
            solver
            (
                const word& fieldName,
                const devicelduMatrix<deviceField>& matrix,
                const FieldField<deviceField, scalar>& interfaceBouCoeffs,
                const FieldField<deviceField, scalar>& interfaceIntCoeffs,
                const UPtrList<const devicelduInterfaceField<deviceField>>& interfaces,
                const dictionary& solverControls
            );

         // Selectors

            //- Return a new solver of given type
            static autoPtr<devicelduMatrix<deviceField>::solver> New
            (
                const word& solverName,
                const word& fieldName,
                const devicelduMatrix<deviceField>& matrix,
                const FieldField<deviceField, scalar>& interfaceBouCoeffs,
                const FieldField<deviceField, scalar>& interfaceIntCoeffs,
                const UPtrList<const devicelduInterfaceField<deviceField>>& interfaces,
                const dictionary& solverControls
            );

            //- Return a new solver given dictionary
            static autoPtr<devicelduMatrix<deviceField>::solver> New
            (
                const word& fieldName,
                const devicelduMatrix<deviceField>& matrix,
                const FieldField<deviceField, scalar>& interfaceBouCoeffs,
                const FieldField<deviceField, scalar>& interfaceIntCoeffs,
                const UPtrList<const devicelduInterfaceField<deviceField>>& interfaces,
                const dictionary& solverControls
            );

        //- Destructor
        virtual ~solver() = default;


        // Member Functions

            const word& fieldName() const noexcept
            {
                return fieldName_;
            }

            const devicelduMatrix& matrix() const noexcept
            {
                return matrix_;
            }

             const FieldField<deviceField, scalar>& interfaceBouCoeffs() const noexcept
             {
                 return interfaceBouCoeffs_;
             }

             const FieldField<deviceField, scalar>& interfaceIntCoeffs() const noexcept
             {
                 return interfaceIntCoeffs_;
             }

             const UPtrList<const devicelduInterfaceField<deviceField>>& interfaces() const noexcept
             {
                 return interfaces_;
             }


            //- Read and reset the solver parameters from the given stream
            virtual void read(const dictionary&);

            //- Solve with given field and rhs
            virtual solverPerformance solve
            (
                deviceField<Foam::scalar>& psi,
                const deviceField<Foam::scalar>& source,
                const direction cmpt=0
            ) const = 0;

    //         //- Solve with given field and rhs (in solveScalar precision).
    //         //  Default is to call solve routine
    //         virtual solverPerformance scalarSolve
    //         (
    //             solveScalarField& psi,
    //             const solveScalarField& source,
    //             const direction cmpt=0
    //         ) const;

    //         //- Return the matrix norm using the specified norm method
    //         solveScalarField::cmptType normFactor
    //         (
    //             const solveScalarField& psi,
    //             const solveScalarField& source,
    //             const solveScalarField& Apsi,
    //             solveScalarField& tmpField,
    //             const devicelduMatrix::normTypes normType
    //         ) const;

            //- Return the matrix norm used to normalise the residual for the
            //- stopping criterion
            scalar normFactor
            (
                const deviceField<scalar>& psi,
                const deviceField<scalar>& source,
                const deviceField<scalar>& Apsi,
                deviceField<scalar>& tmpField
            ) const;

    };

    //- Abstract base-class for devicelduMatrix smoothers
    // class smoother
    // {
    // protected:

        // Protected Data

           /* word fieldName_;
            const devicelduMatrix& matrix_;
            const FieldField<Field, scalar>& interfaceBouCoeffs_;
            const FieldField<Field, scalar>& interfaceIntCoeffs_;
            const lduInterfaceFieldPtrsList& interfaces_; */


    // public:

    //     //- Find the smoother name (directly or from a sub-dictionary)
    //     static word getName(const dictionary&);

    //     //- Runtime type information
    //     virtual const word& type() const = 0;


    //     // Declare run-time constructor selection tables

            /* declareRunTimeSelectionTable
            (
                autoPtr,
                smoother,
                symMatrix,
                (
                    const word& fieldName,
                    const devicelduMatrix& matrix,
                    const FieldField<Field, scalar>& interfaceBouCoeffs,
                    const FieldField<Field, scalar>& interfaceIntCoeffs,
                    const lduInterfaceFieldPtrsList& interfaces
                ),
                (
                    fieldName,
                    matrix,
                    interfaceBouCoeffs,
                    interfaceIntCoeffs,
                    interfaces
                )
            ); */

            /* declareRunTimeSelectionTable
            (
                autoPtr,
                smoother,
                asymMatrix,
                (
                    const word& fieldName,
                    const devicelduMatrix& matrix,
                    const FieldField<Field, scalar>& interfaceBouCoeffs,
                    const FieldField<Field, scalar>& interfaceIntCoeffs,
                    const lduInterfaceFieldPtrsList& interfaces
                ),
                (
                    fieldName,
                    matrix,
                    interfaceBouCoeffs,
                    interfaceIntCoeffs,
                    interfaces
                )
            ); */


    //     // Constructors

    //         //- Construct for given field name, matrix etc
            /* smoother
            (
                const word& fieldName,
                const devicelduMatrix& matrix,
                const FieldField<Field, scalar>& interfaceBouCoeffs,
                const FieldField<Field, scalar>& interfaceIntCoeffs,
                const lduInterfaceFieldPtrsList& interfaces
            ); */


    //     // Selectors

    //         //- Return a new smoother
            /* static autoPtr<smoother> New
            (
                const word& fieldName,
                const devicelduMatrix& matrix,
                const FieldField<Field, scalar>& interfaceBouCoeffs,
                const FieldField<Field, scalar>& interfaceIntCoeffs,
                const lduInterfaceFieldPtrsList& interfaces,
                const dictionary& solverControls
            ); */


    //     //- Destructor
    //     virtual ~smoother() = default;


    //     // Member Functions

            /* const word& fieldName() const noexcept
            {
                return fieldName_;
            } */

            /* const devicelduMatrix& matrix() const noexcept
            {
                return matrix_;
            } */

            /* const FieldField<Field, scalar>& interfaceBouCoeffs() const noexcept
            {
                return interfaceBouCoeffs_;
            } */

            /* const FieldField<Field, scalar>& interfaceIntCoeffs() const noexcept
            {
                return interfaceIntCoeffs_;
            } */

            /* const lduInterfaceFieldPtrsList& interfaces() const noexcept
            {
                return interfaces_;
            } */


            //- Smooth the solution for a given number of sweeps
            /* virtual void smooth
            (
                solveScalarField& psi,
                const scalarField& source,
                const direction cmpt,
                const label nSweeps
            ) const = 0; */

    //         //- Smooth the solution for a given number of sweeps
            /* virtual void scalarSmooth
            (
                solveScalarField& psi,
                const solveScalarField& source,
                const direction cmpt,
                const label nSweeps
            ) const = 0; */
    // };


    //- Abstract base-class for devicelduMatrix preconditioners
    class preconditioner
    {
    protected:

        // Protected Data

            //- Reference to the base-solver this preconditioner is used with
            const solver& solver_;


    public:

        //- Find the preconditioner name (directly or from a sub-dictionary)
        static word getName(const dictionary&);

        //- Runtime type information
        virtual const word& type() const = 0;


        // Declare run-time constructor selection tables

            declareRunTimeSelectionTable
            (
                autoPtr,
                preconditioner,
                symMatrix,
                (
                    const solver& sol,
                    const dictionary& solverControls
                ),
                (sol, solverControls)
            );

            declareRunTimeSelectionTable
            (
                autoPtr,
                preconditioner,
                asymMatrix,
                (
                    const solver& sol,
                    const dictionary& solverControls
                ),
                (sol, solverControls)
            );


        // Constructors

            //- Construct for given solver
            explicit preconditioner(const solver& sol)
            :
                solver_(sol)
            {}


        // Selectors

            //- Return a new preconditioner
            static autoPtr<preconditioner> New
            (
                const solver& sol,
                const dictionary& solverControls
            );


        //- Destructor
        virtual ~preconditioner() = default;


        // Member Functions

            //- Read and reset the preconditioner parameters
            //- from the given stream
            virtual void read(const dictionary&)
            {}

            //- Return wA the preconditioned form of residual rA
            virtual void precondition
            (
                deviceField<Foam::scalar>& wA,
                const deviceField<Foam::scalar>& rA,
                const direction cmpt=0
            ) const = 0;

            //- Return wT the transpose-matrix preconditioned form of
            //- residual rT.
            //  This is only required for preconditioning asymmetric matrices.
            virtual void preconditionT
            (
                deviceField<Foam::scalar>& wT,
                const deviceField<Foam::scalar>& rT,
                const direction cmpt=0
            ) const
            {
                NotImplemented;
            }

            //- Signal end of solver
            // virtual void setFinished(const solverPerformance& perf) const
            // {}
    };

};


// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

} // End namespace Foam

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

#ifdef NoRepository
    #include "devicelduMatrix.C"
    #include "devicelduMatrixUpdateMatrixInterfaces.C"
#endif

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

#endif

// ************************************************************************* //

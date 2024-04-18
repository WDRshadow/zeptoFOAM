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
    Foam::deviceMsrMatrix

Description
    deviceMsrMatrix is a general matrix class in which the coefficients of
    the upper and lower triangular matrix are stored in a single array, 
    while diagonal coefficients are kept separetd.

    Addressing arrays of off-diagonale values  must be supplied for the
    number of values per row and for the values column index.

SourceFiles
    deviceMsrMatrix.H
    deviceMsrMatrix.C

\*---------------------------------------------------------------------------*/

#ifndef Foam_deviceMsrMatrix_H
#define Foam_deviceMsrMatrix_H

#include "Enum.H"
#include "scalar.H"
#include "devicelduMatrix.H"

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

namespace Foam
{

// Forward Declarations
class deviceMsrMatrix;

// Ostream& operator<<(Ostream&, const devicelduMatrix&);
// Ostream& operator<<(Ostream&, const InfoProxy<devicelduMatrix>&);


/*---------------------------------------------------------------------------*\
                           Class deviceMsrMatrix Declaration
\*---------------------------------------------------------------------------*/

class deviceMsrMatrix
{
    // Private Data

        //- Coefficients (not including interfaces)
        deviceField<Foam::scalar> *offDiagValuesPtr_;

        //- Numbers of non-zeros per row
        deviceField<Foam::label> *ownerStartPtr_;
        // int * ownerStartPtr_;

        //- Column indices array
        deviceField<Foam::label> *colIndicesPtr_;

        //- Permutation ldu2csr array
        deviceField<Foam::label> *ldu2msrPerm_;

    // Private methods

        //- Computation of the permutatrion array
        void computePermutation(const devicelduMatrix& lduMatrix);

        //- Computation of the permutatrion array
        void computePermutation
        (
            const devicelduMatrix& lduMatrix,
            const label lowOffGlobal,
            const label uppOffGlobal,
            const deviceField<label>& extRows,
            const deviceField<label>& extCols
        );

public:

    // Public Types

    // Static Data

        // Declare name of the class and its debug switch
        ClassName("deviceMsrMatrix");

    // Constructors

        //- Construct default.
        //  The coefficients are initialized empty.
        deviceMsrMatrix();

        //- Construct as copy
        deviceMsrMatrix(const deviceMsrMatrix& A);

        //- Construct as copy or re-use as specified.
        deviceMsrMatrix(deviceMsrMatrix& A, bool reuse);

        //- Construct given an LDU addressed mesh and an Istream
        //- from which the coefficients are read
        // devicelduMatrix(const lduMesh&, Istream&);


    //- Destructor
        ~deviceMsrMatrix() = default;


    // Member Functions

        // Access to addressing

            //- Return vector of the ownerStart
            const deviceField<label>& ownerStart() const noexcept
            {
                return *ownerStartPtr_;
            }

            //- Return the column index
            const deviceField<label>& colIndices() const noexcept
            {
                return *colIndicesPtr_;
            }

            //- Return the column index
            const deviceField<label>& ldu2msrPerm() const noexcept
            {
                return *ldu2msrPerm_;
            }

            //- Return true if the permutation has been computed
            bool hasPermutation() const noexcept
            {
                return (ldu2msrPerm_);
            }

        // Access to coefficients
            const deviceField<Foam::scalar>& offDiagValues() const;

            bool hasValues() const noexcept
            {
                return (offDiagValuesPtr_);
            }

        // Operations

            //- Apply permutation from LDU to CSR
            void applyPermutation(const devicelduMatrix& lduMatrix);

            //- Apply permutation from LDU to CSR considering the interface values
            void applyPermutation
            (
                const devicelduMatrix& lduMatrix,
                const label diagIndexGlobal,
                const label lowOffGlobal,
                const label uppOffGlobal,
                const deviceField<label>& extRows,
                const deviceField<label>& extCols,
                const deviceField<scalar>& extVals
            );

            //- Apply permutation from LDU to CSR considering the interface values
            void applyPermutation
            (
                const devicelduMatrix& lduMatrix,
                const deviceField<scalar>& extVals
            );

            //- Deallocate useless addressing pointer
            void clearAddressing();

            //- Deallocate useless addressing pointer
            void finalize();

};


// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

} // End namespace Foam

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

/* #ifdef NoRepository
    #include "lduMatrixTemplates.C"
#endif */

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

#endif

// ************************************************************************* //

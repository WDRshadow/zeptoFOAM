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
    class devicelduInterfaceField

Description
    An abstract base class for implicitly-coupled interface fields
    e.g. processor and cyclic patch fields.

SourceFiles
    devicelduIntefaceField.C

*/

#include "Pstream.H"
#include "devicelduMatrix.H"
#ifdef have_cuda
#include "cudaField.H"
#else
#include "cpuField.H"
#endif

#ifndef device_ldu_Interface_Field_H
#define device_ldu_Interface_Field_H

namespace Foam
{

// Forward Declarations
template<template<class> class deviceField>
class deviceLduMatrix;

/*---------------------------------------------------------------------------*\
              Class devicelduInterfaceField Declaration
\*---------------------------------------------------------------------------*/

template<template<class> class deviceField>
class devicelduInterfaceField
{

private:
    // Private Data

        //- Update index used so that updateInterfaceMatrix is called only once
        //- during the construction of the matrix
        mutable bool updatedMatrix_;


public:
    // Generated Methods

        //- No copy construct
        devicelduInterfaceField(const devicelduInterfaceField&) = delete;

        //- No copy assignment
        void operator=(const devicelduInterfaceField&) = delete;


    // Constructors

        //- Construct
        devicelduInterfaceField();

    // Default destructor for the class
    virtual ~devicelduInterfaceField() = default;

    // Member Functions

    // Coupled Interface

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

        // Coupled interface functionality

            //- Initialise neighbour matrix update
            virtual void initInterfaceMatrixUpdate
            (
                deviceField<scalar>& result,
                const bool add,
                //const lduAddressing& lduAddr,
                const label patchId,
                const deviceField<scalar>& psiInternal,
                const deviceField<scalar>& coeffs,
                const direction cmpt,
                const Pstream::commsTypes commsType
            ) const
            {
                NotImplemented;
            }
//
            //- Update result field based on interface functionality
            virtual void updateInterfaceMatrix
            (
                deviceField<scalar>& result,
                const bool add,
                //const lduAddressing& lduAddr,
                const label patchId,
                const deviceField<scalar>& psiInternal,
                const deviceField<scalar>& coeffs,
                const direction cmpt,
                const Pstream::commsTypes commsType
            ) const = 0;

    // Housekeeping

        //- Adjust whether matrix has been updated.
        //  \deprecated Prefer the updatedMatrix(bool) setter (JAN-2023)
        bool& updatedMatrix() noexcept
        {
            return updatedMatrix_;
        }
};

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

} // End namespace Foam

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

#endif

// ************************************************************************* //

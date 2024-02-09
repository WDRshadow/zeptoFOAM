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
    class deviceLduInterfaceField

Description
    An abstract base class for implicitly-coupled interface fields
    e.g. processor and cyclic patch fields.

SourceFiles
    deviceLduIntefaceField.C

*/

#include "Pstream.H"
#include "devicelduMatrix.H"
#include "devicelduInterfaceField.H"
#ifdef have_cuda
#include "cudaField.H"
#else
#include "cpuField.H"
#endif

#ifndef device_Ldu_Interface_Field_H
#define device_Ldu_Interface_Field_H

namespace Foam
{

// Forward Declarations
template<template<class> class deviceField>
class deviceLduMatrix;

template<template<class> class deviceField>
class devicelduInterfaceField;


/*---------------------------------------------------------------------------*\
              Class deviceLduInterfaceField Declaration
\*---------------------------------------------------------------------------*/

template <template<class> class deviceField, typename T>
class deviceLduInterfaceField
:
    public devicelduInterfaceField<deviceField>
{

private:
    // Private member functions
        //- No copy construct
        deviceLduInterfaceField(const deviceLduInterfaceField&) = delete;

        //- No copy assignment
        void operator=(const deviceLduInterfaceField&) = delete;

public:
    // Constructors

        //- Construct given coupled patch
        deviceLduInterfaceField();

    // Default destructor for the class
    virtual ~deviceLduInterfaceField() = default;

    // Member Functions

        // Coupled interface functionality

            //- Initialise neighbour matrix update
            virtual void initInterfaceMatrixUpdate
            (
                deviceField<T>&,
                const bool add,
                //const lduAddressing&,
                const label interfacei,
                const deviceField<T>&,
                const deviceField<scalar>&,
                const Pstream::commsTypes commsType
            ) const
            {}

            //- Update result field based on interface functionality
            virtual void updateInterfaceMatrix
            (
                deviceField<T>&,
                const bool add,
                //const lduAddressing&,
                const label interfacei,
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

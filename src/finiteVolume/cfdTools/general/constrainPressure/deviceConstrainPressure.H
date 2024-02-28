/*---------------------------------------------------------------------------*\
  =========                 |
  \\      /  F ield         | OpenFOAM: The Open Source CFD Toolbox
   \\    /   O peration     |
    \\  /    A nd           | www.openfoam.com
     \\/     M anipulation  |
-------------------------------------------------------------------------------
    Copyright (C) 2016 OpenFOAM Foundation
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
    Foam::deviceConstrainPressure

Description

SourceFiles
    deviceConstrainPressure.C

\*---------------------------------------------------------------------------*/

#ifndef deviceConstrainPressure_H
#define deviceConstrainPressure_H

#include "deviceVolumeField.H"
#include "deviceSurfaceField.H"
// #include "IOMRFZoneList.H"

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

namespace Foam
{

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

/*---------------------------------------------------------------------------*\
                           Class deviceNullMRF Declaration
\*---------------------------------------------------------------------------*/

class deviceNullMRF
{
public:

    // Constructors

        //- Construct null
        deviceNullMRF()
        {}


    // Member Functions

        //- Return the argument unchanged
        template<class Type>
        inline const Type& relative(const Type& U) const
        {
            return U;
        }

        //- Return the argument unchanged
        template<class Type>
        inline const Type& relative(const Type& U, const label patchi) const
        {
            return U;
        }
};


// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

template<template<class> class deviceField, /*class RhoType,*/ class RAUType, class MRFType>
void constrainPressure
(
    deviceVolumeField<deviceField, scalar>& p,
    // const RhoType& rho,
    const deviceVolumeField<deviceField, vector>& U,
    const deviceSurfaceField<deviceField, scalar>& phiHbyA,
    const RAUType& rhorAU,
    const MRFType& MRF
);

/* template<template<class> class deviceField, class RAUType>
void constrainPressure
(
    deviceVolumeField<deviceField, scalar>& p,
    const deviceVolumeField<deviceField, scalar>& rho,
    const deviceVolumeField<deviceField, vector>& U,
    const deviceScalarField<deviceField, scalar>& phiHbyA,
    const RAUType& rhorAU
); */

/* template<template<class> class deviceField, class RAUType, class MRFType>
void constrainPressure
(
    deviceVolumeField<deviceField, scalar>& p,
    const deviceVolumeField<deviceField, vector>& U,
    const deviceScalarField<deviceField, scalar>& phiHbyA,
    const RAUType& rAU,
    const MRFType& MRF
); */

template<template<class> class deviceField, class RAUType>
void constrainPressure
(
    deviceVolumeField<deviceField, scalar>& p,
    const deviceVolumeField<deviceField, vector>& U,
    const deviceSurfaceField<deviceField, scalar>& phiHbyA,
    const RAUType& rAU
);


// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

} // End namespace Foam

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

#ifdef NoRepository
    #include "deviceConstrainPressure.C"
#endif

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

#endif

// ************************************************************************* //

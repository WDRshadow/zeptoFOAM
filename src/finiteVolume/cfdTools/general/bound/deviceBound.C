/*---------------------------------------------------------------------------*\
    Copyright (C) 2023-2024 CINECA
    Copyright (C) 2016 OpenFOAM Foundation
    Copyright (C) 2021 OpenCFD Ltd.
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

\*---------------------------------------------------------------------------*/

#include "deviceBound.H"
#include "devicefvcAverage.H"
#include "deviceGeometricField.H"
#include "deviceGeometricScalarField.H"

// * * * * * * * * * * * * * * * Global Functions  * * * * * * * * * * * * * //

Foam::deviceVolScalarField&
Foam::bound(deviceVolScalarField& vsf, const dimensionedScalar& lowerBound)
{   
    const scalar minVsf = gMin(vsf.internalField()); // WARNING: min local rank function
                                                    // TODO: gmin global funtion

    if (minVsf < lowerBound.value())
    {
        Info<< "bounding " << vsf.name()
            << ", min: " << minVsf
            << " max: " << gMax(vsf.internalField())
            << " average: " << gAverage(vsf.internalField())
            << endl;

        vsf.internalField() = max
        (
            max
            (
                vsf.internalField(),
                devicefvc::average(max(vsf, lowerBound)())().internalField()
                * fpos0(-vsf.internalField())
            )(),
            lowerBound.value()
        );

        // vsf.boundaryFieldRef() = max(vsf.boundaryField(), lowerBound.value());
        for(label patchi=0; patchi<vsf.boundaryField().numPatches(); ++patchi)
        {
            vsf.boundaryField()[patchi] = max(vsf.boundaryField()[patchi], lowerBound.value())();
        }

        //- Give coupled bcs chance to update since cell values changed
        // vsf.boundaryFieldRef().evaluateCoupled<coupledFvPatch>();
    }

    return vsf;
}


// ************************************************************************* //

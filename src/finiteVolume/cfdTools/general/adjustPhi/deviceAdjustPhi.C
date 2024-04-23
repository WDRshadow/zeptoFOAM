/*---------------------------------------------------------------------------*\
  =========                 |
  \\      /  F ield         | OpenFOAM: The Open Source CFD Toolbox
   \\    /   O peration     |
    \\  /    A nd           | www.openfoam.com
     \\/     M anipulation  |
-------------------------------------------------------------------------------
    Copyright (C) 2011-2016 OpenFOAM Foundation
    Copyright (C) 2019 OpenCFD Ltd.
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

#include "deviceAdjustPhi.H"
#include "deviceGeometricField.H"

bool Foam::adjustPhi
(
    deviceSurfaceScalarField& phi,
    const deviceVolVectorField& U,
    deviceVolScalarField& p
)
{
    bool result = false;

    if (p.needReference())
    {
        scalar massIn = 0.0;
        scalar fixedMassOut = 0.0;
        scalar adjustableMassOut = 0.0;

        label numPatches = phi.boundaryField().numPatches();
        for (label patchi=0; patchi<numPatches; ++patchi)
        {
            if (!phi.boundaryField()[patchi].coupled())
            {
                const deviceField<scalar>& pphi = phi.boundaryField()[patchi];
                const label nPatchFaces = phi.boundaryField()[patchi].size();
                if (U.boundaryField()[patchi].fixesValue() && true /*&& !isA<inletOutletFvPatchVectorField>(Up)*/)
                {

                    std::visit
                    (
                        [
                            nPatchFaces,
                            &pphi,
                            &massIn,
                            &fixedMassOut
                        ]
                        (const auto& exec)
                        {
                            exec.massInOut
                            (
                                nPatchFaces,
                                pphi,
                                massIn,
                                fixedMassOut
                            );
                        },
                        deviceAdjustPhiExec
                    );

                }
                else
                {

                    std::visit
                    (
                        [
                            nPatchFaces,
                            &pphi,
                            &massIn,
                            &adjustableMassOut
                        ]
                        (const auto& exec)
                        {
                            exec.massInOut
                            (
                                nPatchFaces,
                                pphi,
                                massIn,
                                adjustableMassOut
                            );
                        },
                        deviceAdjustPhiExec
                    );

                }
            }
        }

        // Calculate the total flux in the domain, used for normalisation
        scalar totalFlux =  VSMALL + normL1(phi.internalField());

        reduce(massIn, sumOp<scalar>());
        reduce(fixedMassOut, sumOp<scalar>());
        reduce(adjustableMassOut, sumOp<scalar>());

        scalar massCorr;
        scalar magAdjustableMassOut = mag(adjustableMassOut);

        if
        (
            magAdjustableMassOut > VSMALL
         && magAdjustableMassOut/totalFlux > SMALL
        )
        {
            massCorr = (massIn - fixedMassOut)/adjustableMassOut;
        }
        else if (mag(fixedMassOut - massIn)/totalFlux > 1e-8)
        {
            FatalErrorInFunction
                << "Continuity error cannot be removed by adjusting the"
                   " outflow.\nPlease check the velocity boundary conditions"
                   " and/or run potentialFoam to initialise the outflow." << nl
                << "Total flux              : " << totalFlux << nl
                << "Specified mass inflow   : " << massIn << nl
                << "Specified mass outflow  : " << fixedMassOut << nl
                << "Adjustable mass outflow : " << adjustableMassOut << nl
                << exit(FatalError);
        }

        for (label patchi = 0; patchi < numPatches; ++patchi)
        {
            if (!phi.boundaryField()[patchi].coupled())
            {
                if (!U.boundaryField()[patchi].fixesValue() || false /*|| isA<inletOutletFvPatchVectorField>(Up)*/)
                {
                    deviceField<scalar>& pphi = phi.boundaryField()[patchi];
                    const label nPatchFaces = phi.boundaryField()[patchi].size();
                    std::visit
                    (
                        [
                            nPatchFaces,
                            massCorr,
                            &pphi
                        ]
                        (const auto& exec)
                        {
                            exec.adjustPhi
                            (
                                nPatchFaces,
                                massCorr,
                                pphi
                            );
                        },
                        deviceAdjustPhiExec
                    );

                }
            }
        }
        deviceSynchronize();

        result =  mag(massIn)/totalFlux < SMALL
            && mag(fixedMassOut)/totalFlux < SMALL
            && mag(adjustableMassOut)/totalFlux < SMALL;
    }

    return result;
}

// ************************************************************************* //

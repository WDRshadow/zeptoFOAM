/*---------------------------------------------------------------------------*\
  =========                 |
  \\      /  F ield         | OpenFOAM: The Open Source CFD Toolbox
   \\    /   O peration     |
    \\  /    A nd           | www.openfoam.com
     \\/     M anipulation  |
-------------------------------------------------------------------------------
    Copyright (C) 2011-2018 OpenFOAM Foundation
    Copyright (C) 2017-2021 OpenCFD Ltd.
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

#include "fv.H"
#include "HashTable.H"
#include "surfaceInterpolate.H"
#include "deviceSurfaceInterpolate.H"
#include "fvMatrix.H"
#include "cyclicAMIFvPatch.H"
#include "registerSwitch.H"
#include "deviceDdtScheme.H"
#include "kernels.H"

#ifdef have_cuda
template<class Type>Foam::fv::deviceDdtSchemeExecutor Foam::fv::deviceDdtScheme<Type>::exec_ = cudaDdtSchemeExecutor();
#else
template<class Type>Foam::fv::deviceDdtSchemeExecutor Foam::fv::deviceDdtScheme<Type>::exec_ = cpuDdtSchemeExecutor();
#endif

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

namespace Foam
{

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

namespace fv
{

// * * * * * * * * * * * * * * * * * Selectors * * * * * * * * * * * * * * * //

template<class Type>
tmp<deviceDdtScheme<Type>> deviceDdtScheme<Type>::New
(
    const fvMesh& mesh,
    Istream& schemeData
)
{
    if (fv::debug)
    {
        InfoInFunction << "Constructing deviceDdtScheme<Type>" << endl;
    }

    if (schemeData.eof())
    {
        FatalIOErrorInFunction(schemeData)
            << "Ddt scheme not specified" << endl << endl
            << "Valid ddt schemes are :" << endl
            << IstreamConstructorTablePtr_->sortedToc()
            << exit(FatalIOError);
    }

    const word schemeName(schemeData);

    auto* ctorPtr = IstreamConstructorTable(schemeName);

    if (!ctorPtr)
    {
        FatalIOErrorInLookup
        (
            schemeData,
            "ddt",
            schemeName,
            *IstreamConstructorTablePtr_
        ) << exit(FatalIOError);
    }

    return ctorPtr(mesh, schemeData);
}

template<class Type>
tmp<deviceSurfaceScalarField> deviceDdtScheme<Type>::fvcDdtPhiCoeff
(
    const deviceGeometricField<Type, fvPatchField, volMesh>& U,
    const fluxFieldType& phi
)
{
    //if (experimentalDdtCorr)
    //{
    //    //return
    //    //    fvcDdtPhiCoeffExperimental
    //    //    (
    //    //        U,
    //    //        phi,
    //    //        phi - fvc::dotInterpolate(mesh().Sf(), U)
    //    //    );
    //}
    //else
    //{
        return
            fvcDdtPhiCoeff
            (
                U,
                phi,
                phi - devicefvc::dotInterpolate(U.mesh().Sf(), U)
            );
    //}
}

template<class Type>
tmp<deviceSurfaceScalarField> deviceDdtScheme<Type>::fvcDdtPhiCoeff
(
    const deviceGeometricField<Type, fvPatchField, volMesh>& U,
    const fluxFieldType& phi,
    const fluxFieldType& phiCorr
)
{
    if (fv::debug)
    {
        InfoInFunction << "Using standard version" << endl;
    }

    tmp<deviceSurfaceScalarField> tddtCouplingCoeff
    (
        new deviceSurfaceScalarField
        (
            "ddtCouplingCoeff",
            U.mesh(),
            scalar(1)
        )
    );

    deviceSurfaceScalarField& ddtCouplingCoeff = tddtCouplingCoeff.ref();

    if (ddtPhiCoeff_ < 0)
    {
        // Internal field
        const label nFaces = phi.mesh().nInternalFaces();
        const deviceField<typename flux<Type>::type>& iphi = phi.internalField();
        const deviceField<typename flux<Type>::type>& iphiCorr = phiCorr.internalField();
        deviceField<scalar>& iddtCouplingCoeff = ddtCouplingCoeff.internalField();

        std::visit
        (
            [
                nFaces,
                &iphi,
                &iphiCorr,
                &iddtCouplingCoeff
            ]
            (const auto& exec)
            {
                exec.template fvcDdtPhiCoeff<typename flux<Type>::type>
                (
                    nFaces,
                    iphi,
                    iphiCorr,
                    iddtCouplingCoeff
                );
            },
            exec_
        );
        deviceSynchronize();
        // Patch fields

        for (label patchi = 0; patchi < phi.boundaryField().numPatches(); ++patchi)
        {
            const label nFaces = phi.boundaryField()[patchi].size();
            const deviceField<typename flux<Type>::type>& pphi = phi.boundaryField()[patchi];
            const deviceField<typename flux<Type>::type>& pphiCorr = phiCorr.boundaryField()[patchi];
            deviceField<scalar>& pddtCouplingCoeff = ddtCouplingCoeff.boundaryField()[patchi];

            std::visit
            (
                [
                    nFaces,
                    &pphi,
                    &pphiCorr,
                    &pddtCouplingCoeff
                ]
                (const auto& exec)
                {
                    exec.template fvcDdtPhiCoeff<typename flux<Type>::type>
                    (
                        nFaces,
                        pphi,
                        pphiCorr,
                        pddtCouplingCoeff
                    );
                },
                exec_
            );

        }
        deviceSynchronize();
    }
    else
    {
        // Internal field
        ddtCouplingCoeff.internalField() = ddtPhiCoeff_;

        // Patch fields
        for (label patchi = 0; patchi < phi.boundaryField().numPatches(); ++patchi)
        {
            ddtCouplingCoeff.boundaryField()[patchi] = ddtPhiCoeff_;
        }
    }

    auto& ccbf = ddtCouplingCoeff.boundaryField();

    for(label patchi = 0; patchi < U.boundaryField().numPatches(); ++patchi)
    {
        if
        (
            U.boundaryField()[patchi].fixesValue()
         || isA<cyclicAMIFvPatch>(U.mesh().openFoamMesh().boundary()[patchi])
        )
        {
            ccbf[patchi] = 0.0;
        }
    }

    /* if (debug > 1)
    {
        InfoInFunction
            << "ddtCouplingCoeff mean max min = "
            << gAverage(ddtCouplingCoeff.primitiveField())
            << " " << gMax(ddtCouplingCoeff.primitiveField())
            << " " << gMin(ddtCouplingCoeff.primitiveField())
            << endl;
    } */

    return tddtCouplingCoeff;
}

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

} // End namespace fv

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

} // End namespace Foam


// ************************************************************************* //

/*---------------------------------------------------------------------------*\
-------------------------------------------------------------------------------
    Copyright (C) 2023-2024 CINECA
    Copyright (C) 2011-2016 OpenFOAM Foundation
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

\*---------------------------------------------------------------------------*/

#include "deviceLimitedSurfaceInterpolationScheme.H"

#ifdef have_cuda
template<class Type>Foam::deviceLimitedSurfaceInterpolationSchemeExecutor
Foam::deviceLimitedSurfaceInterpolationScheme<Type>::exec_ = cudaLimitedSurfaceInterpolationSchemeExecutor();
#else
template<class Type>Foam::deviceLimitedSurfaceInterpolationSchemeExecutor
Foam::deviceLimitedSurfaceInterpolationScheme<Type>::exec_ = cpuLimitedSurfaceInterpolationSchemeExecutor();
#endif

// * * * * * * * * * * * * * * * * * Selectors * * * * * * * * * * * * * * * //

template<class Type>
Foam::tmp<Foam::deviceLimitedSurfaceInterpolationScheme<Type>>
Foam::deviceLimitedSurfaceInterpolationScheme<Type>::New
(
    const fvMesh& mesh,
    Istream& schemeData
)
{
    if (surfaceInterpolation::debug)
    {
        InfoInFunction
            << "Constructing limitedSurfaceInterpolationScheme<Type>" << endl;
    }

    if (schemeData.eof())
    {
        FatalIOErrorInFunction(schemeData)
            << "Discretisation scheme not specified"
            << endl << endl
            << "Valid schemes are :" << endl
            << MeshConstructorTablePtr_->sortedToc()
            << exit(FatalIOError);
    }

    const word schemeName(schemeData);

    auto* ctorPtr = MeshConstructorTable(schemeName);

    Info << "Running limitedScheme" << nl;

    if (!ctorPtr)
    {
        FatalIOErrorInLookup
        (
            schemeData,
            "discretisation",
            schemeName,
            *MeshConstructorTablePtr_
        ) << exit(FatalIOError);
    }

    return ctorPtr(mesh, schemeData);
}


template<class Type>
Foam::tmp<Foam::deviceLimitedSurfaceInterpolationScheme<Type>>
Foam::deviceLimitedSurfaceInterpolationScheme<Type>::New
(
    const fvMesh& mesh,
    const deviceSurfaceScalarField& faceFlux,
    Istream& schemeData
)
{
    if (surfaceInterpolation::debug)
    {
        InfoInFunction
            << "Constructing deviceLimitedSurfaceInterpolationScheme<Type>"
            << endl;
    }

    if (schemeData.eof())
    {
        FatalIOErrorInFunction(schemeData)
            << "Discretisation scheme not specified"
            << endl << endl
            << "Valid schemes are :" << endl
            << MeshConstructorTablePtr_->sortedToc()
            << exit(FatalIOError);
    }

    const word schemeName(schemeData);

    Info << "calling deviceLimited" << nl;

    auto* ctorPtr = MeshFluxConstructorTable(schemeName);

    if (!ctorPtr)
    {
        FatalIOErrorInLookup
        (
            schemeData,
            "discretisation",
            schemeName,
            *MeshFluxConstructorTablePtr_
        ) << exit(FatalIOError);
    }

    return ctorPtr(mesh, faceFlux, schemeData);
}


// * * * * * * * * * * * * * * * * Destructor  * * * * * * * * * * * * * * * //

template<class Type>
Foam::deviceLimitedSurfaceInterpolationScheme<Type>::
~deviceLimitedSurfaceInterpolationScheme()
{}


// * * * * * * * * * * * * * * * Member Functions  * * * * * * * * * * * * * //

template<class Type>
Foam::tmp<Foam::deviceSurfaceScalarField>
Foam::deviceLimitedSurfaceInterpolationScheme<Type>::weights
(
    const deviceGeometricField<Type, fvPatchField, volMesh>& phi,
    const deviceSurfaceScalarField& CDweights,
    tmp<deviceSurfaceScalarField> tLimiter
) const
{
    // Note that here the weights field is initialised as the limiter
    // from which the weight is calculated using the limiter value
    deviceSurfaceScalarField& Weights = tLimiter.ref();

    deviceField<scalar>& iWeights = Weights.internalField();
    const deviceField<scalar>& iFaceFlux = faceFlux_.internalField();
    const deviceField<scalar>& iCDweights = CDweights.internalField();

    std::visit([this, &iCDweights, &iFaceFlux, &iWeights](const auto& exec)
               { exec.weights(iCDweights, iFaceFlux, iWeights); },
                 exec_);

    const label numPatches = faceFlux_.mesh().boundaryMesh().size();
    for (label patchi=0; patchi<numPatches; ++patchi)
    {
         tmp<deviceField<scalar>> tpWeights = Weights.boundaryField()[patchi].patchInternalField();
         deviceField<scalar>& pWeights = tpWeights.ref();

         tmp<deviceField<scalar>> tpFaceFlux = faceFlux_.boundaryField()[patchi].patchInternalField();
         const deviceField<scalar>& pFaceFlux = tpFaceFlux.cref();

         tmp<deviceField<scalar>> tpCDweights = CDweights.boundaryField()[patchi].patchInternalField();
         const deviceField<scalar>& pCDweights = tpCDweights.cref();

         std::visit([this, &pCDweights, &pFaceFlux, &pWeights](const auto& exec)
           { exec.weights(pCDweights, pFaceFlux, pWeights); },
             exec_);
    }

    return tLimiter;
}

template<class Type>
Foam::tmp<Foam::deviceSurfaceScalarField>
Foam::deviceLimitedSurfaceInterpolationScheme<Type>::weights
(
    const deviceGeometricField<Type, fvPatchField, volMesh>& phi
) const
{
    Info << "upwind weights" << nl;
    return this->weights
    (
        phi,
        phi.mesh().deviceSurfaceInterpolation::weights(),
        this->limiter(phi)
    );
}

template<class Type>
Foam::tmp<Foam::deviceGeometricField<Type, Foam::fvsPatchField, Foam::surfaceMesh>>
Foam::deviceLimitedSurfaceInterpolationScheme<Type>::flux
(
    const deviceGeometricField<Type, fvPatchField, volMesh>& phi
) const
{
    return faceFlux_*this->interpolate(phi);
}


// ************************************************************************* //

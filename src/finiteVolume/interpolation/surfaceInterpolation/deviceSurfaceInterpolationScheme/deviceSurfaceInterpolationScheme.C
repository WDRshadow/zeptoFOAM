/*---------------------------------------------------------------------------*\
  =========                 |
  \\      /  F ield         | OpenFOAM: The Open Source CFD Toolbox
   \\    /   O peration     |
    \\  /    A nd           | www.openfoam.com
     \\/     M anipulation  |
-------------------------------------------------------------------------------
    Copyright (C) 2011-2016 OpenFOAM Foundation
    Copyright (C) 2019-2023 OpenCFD Ltd.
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

#include "deviceSurfaceInterpolationScheme.H"
#include "deviceGeometricField.H"
#include "kernels.H"

#ifdef have_cuda
template<class Type>Foam::deviceSurfaceInterpolationSchemeExecutor Foam::deviceSurfaceInterpolationScheme<Type>::exec_ = cudaSurfaceInterpolationSchemeExecutor();
#else
template<class Type>Foam::deviceSurfaceInterpolationSchemeExecutor Foam::deviceSurfaceInterpolationScheme<Type>::exec_ = cpuSurfaceInterpolationSchemeExecutor();
#endif

// * * * * * * * * * * * * * * * * * Selectors * * * * * * * * * * * * * * * //

template<class Type>
Foam::tmp<Foam::deviceSurfaceInterpolationScheme<Type>>
Foam::deviceSurfaceInterpolationScheme<Type>::New
(
    const fvMesh& mesh,
    Istream& schemeData
)
{
    if (schemeData.eof())
    {
        FatalIOErrorInFunction(schemeData)
            << "Discretisation scheme not specified\n\n"
            << "Valid schemes:\n"
            << MeshConstructorTablePtr_->sortedToc()
            << exit(FatalIOError);
    }

    const word schemeName(schemeData);

    if (deviceSurfaceInterpolationScheme<Type>::debug)
    {
        InfoInFunction << "Discretisation scheme = " << schemeName << endl;
    }

    auto* ctorPtr = MeshConstructorTable(schemeName);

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
Foam::tmp<Foam::deviceSurfaceInterpolationScheme<Type>>
Foam::deviceSurfaceInterpolationScheme<Type>::New
(
    const fvMesh& mesh,
    const deviceSurfaceScalarField& faceFlux,
    Istream& schemeData
)
{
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

    if (deviceSurfaceInterpolationScheme<Type>::debug)
    {
        InfoInFunction << "Discretisation scheme = " << schemeName << endl;
    }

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

// * * * * * * * * * * * * * * * Member Functions  * * * * * * * * * * * * * //

template<class Type>
Foam::tmp
<
    Foam::deviceGeometricField
    <
        typename Foam::innerProduct<Foam::vector, Type>::type,
        Foam::fvsPatchField,
        Foam::surfaceMesh
    >
>
Foam::deviceSurfaceInterpolationScheme<Type>::dotInterpolate
(
    const Foam::deviceGeometricField<Foam::vector, fvsPatchField, surfaceMesh>& Sf,
    const tmp<deviceGeometricField<Type, fvPatchField, volMesh>>& tvf
) const
{
    tmp
    <
        deviceGeometricField
        <
            typename Foam::innerProduct<Foam::vector, Type>::type,
            Foam::fvsPatchField,
            Foam::surfaceMesh
        >
    > tSfDotinterpVf = dotInterpolate(Sf, tvf());

    tvf.clear();
    return tSfDotinterpVf;
}

template<class Type>
Foam::tmp<Foam::deviceGeometricField<Type, Foam::fvsPatchField, Foam::surfaceMesh>>
Foam::deviceSurfaceInterpolationScheme<Type>::interpolate
(
    const tmp<deviceGeometricField<Type, fvPatchField, volMesh>>& tvf
) const
{
    tmp<deviceGeometricField<Type, fvsPatchField, surfaceMesh>> tinterpVf
        = interpolate(tvf());
    tvf.clear();
    return tinterpVf;
}


template<class Type>
Foam::tmp
<
    Foam::deviceGeometricField
    <
        typename Foam::innerProduct<Foam::vector, Type>::type,
        Foam::fvsPatchField,
        Foam::surfaceMesh
    >
>
Foam::deviceSurfaceInterpolationScheme<Type>::dotInterpolate
(
     const Foam::deviceGeometricField<Foam::vector, fvsPatchField, surfaceMesh>& Sf,
     const Foam::deviceGeometricField<Type, fvPatchField, volMesh>& vf,
     const Foam::tmp<Foam::deviceGeometricField<Foam::scalar, fvsPatchField, surfaceMesh>>& tlambdas
)
{
    tmp
    <
        deviceGeometricField
        <
            typename Foam::innerProduct<Foam::vector, Type>::type,
            fvsPatchField,
            surfaceMesh
        >
    > tsf
    (
        new deviceGeometricField
        <
            typename Foam::innerProduct<Foam::vector, Type>::type,
            fvsPatchField,
            surfaceMesh
        >
        (
            vf.name(),
            vf.mesh()
        )
    );

    const label nFaces = vf.mesh().nInternalFaces();

    const deviceField<label>& owner = vf.mesh().owner();
    const deviceField<label>& neighbour = vf.mesh().neighbour();
    const deviceField<vector>& Sfi = Sf.internalField();
    const deviceField<Type>& vfi = vf.internalField();
    const deviceField<scalar>& lambda = tlambdas.cref().internalField();
    deviceField<typename innerProduct<vector, Type>::type>& sfi = tsf.ref().internalField();

    std::visit
    (
        [
            nFaces,
            &owner,
            &neighbour,
            &Sfi,
            &vfi,
            &lambda,
            &sfi
        ]
        (const auto& exec)
        {
            exec.template dotInterpolateInternal<Type>
            (
                nFaces,
                owner,
                neighbour,
                Sfi,
                vfi,
                lambda,
                sfi
            );
        },
        exec_
    );
    deviceSynchronize();

    const label numPatches = vf.mesh().boundaryMesh().size();
    for (label patchi = 0; patchi < numPatches; ++patchi)
    {
        const label patchSize = vf.mesh().boundaryMesh()[patchi].size();

        const deviceField<vector>& pSf = Sf.boundaryField()[patchi];
        deviceField<typename innerProduct<vector, Type>::type>& psf = tsf.ref().boundaryField()[patchi];

        if (vf.boundaryField()[patchi].coupled())
        {
            tmp<deviceField<Type>> tpvfInt = vf.boundaryField()[patchi].patchInternalField();
            const deviceField<Type>& pvfInt = tpvfInt.cref();
            tmp<deviceField<Type>> tpvfNei = vf.boundaryField()[patchi].patchNeighbourField();
            const deviceField<Type>& pvfNei = tpvfNei.cref();
            const deviceField<scalar>& pLambda = tlambdas.cref().boundaryField()[patchi];

            std::visit
            (
                [
                    patchSize,
                    &pSf,
                    &pvfInt,
                    &pvfNei,
                    &pLambda,
                    &psf
                ]
                (const auto& exec)
                {
                    exec.template dotInterpolateCoupledBoundary<Type>
                    (
                        patchSize,
                        pSf,
                        pvfInt,
                        pvfNei,
                        pLambda,
                        psf
                    );
                },
                exec_
            );

        }
        else
        {
            const deviceField<Type>& pvf = vf.boundaryField()[patchi];

            std::visit
            (
                [
                    patchSize,
                    &pSf,
                    &pvf,
                    &psf
                ]
                (const auto& exec)
                {
                    exec.template dotInterpolateBoundary<Type>
                    (
                        patchSize,
                        pSf,
                        pvf,
                        psf
                    );
                },
                exec_
            );

        }
    }
    deviceSynchronize();

    return tsf;
}

template<class Type>
Foam::tmp
<
    Foam::deviceGeometricField
    <
        typename Foam::innerProduct<Foam::vector, Type>::type,
        Foam::fvsPatchField,
        Foam::surfaceMesh
    >
>
Foam::deviceSurfaceInterpolationScheme<Type>::dotInterpolate
(
    const Foam::deviceGeometricField<Foam::vector, fvsPatchField, surfaceMesh>& Sf,
    const deviceGeometricField<Type, fvPatchField, volMesh>& vf
) const
{
    if (deviceSurfaceInterpolationScheme<Type>::debug)
    {
        InfoInFunction
            << "Interpolating "
            // << vf.type() << " "
            << vf.name()
            << " from cells to faces"
            << endl;
    }

    tmp
    <
        deviceGeometricField
        <
            typename innerProduct<vector, Type>::type,
            fvsPatchField,
            surfaceMesh
        >
    > tsf = dotInterpolate(Sf, vf, weights(vf));

    // tsf.ref().oriented() = Sf.oriented();

    if (corrected())
    {
        Info << "Missing explicit correction implementation" << nl;
        // tsf.ref() += Sf & correction(vf);
    }

    return tsf;
}

template<class Type>
Foam::tmp<Foam::deviceGeometricField<Type, Foam::fvsPatchField, Foam::surfaceMesh>>
Foam::deviceSurfaceInterpolationScheme<Type>::interpolate
(
    const deviceGeometricField<Type, fvPatchField, volMesh>& vf,
    const tmp<deviceSurfaceScalarField>& tlambdas
)
{
    tmp
    <
        deviceGeometricField
        <
            Type,
            fvsPatchField,
            surfaceMesh
        >
    > tsf
    (
        new deviceGeometricField
        <
            Type,
            fvsPatchField,
            surfaceMesh
        >
        (
            vf.name(),
            vf.mesh()
        )
    );

    const label nFaces = vf.mesh().nInternalFaces();

    const deviceField<label>& owner = vf.mesh().owner();
    const deviceField<label>& neighbour = vf.mesh().neighbour();
    const deviceField<Type>& vfi = vf.internalField();
    const deviceField<scalar>& lambda = tlambdas.cref().internalField();
    deviceField<Type>& sfi = tsf.ref().internalField();

    std::visit
    (
        [
            nFaces,
            &owner,
            &neighbour,
            &vfi,
            &lambda,
            &sfi
        ]
        (const auto& exec)
        {
            exec.template interpolateInternal<Type>
            (
                nFaces,
                owner,
                neighbour,
                vfi,
                lambda,
                sfi
            );
        },
        exec_
    );
    deviceSynchronize();

    const label numPatches = vf.mesh().boundaryMesh().size();
    for (label patchi = 0; patchi < numPatches; ++patchi)
    {
        const label patchSize = vf.mesh().boundaryMesh()[patchi].size();

        deviceField<Type>& psf = tsf.ref().boundaryField()[patchi];

        if (vf.boundaryField()[patchi].coupled())
        {
            tmp<deviceField<Type>> tpvfInt = vf.boundaryField()[patchi].patchInternalField();
            const deviceField<Type>& pvfInt = tpvfInt.cref();
            tmp<deviceField<Type>> tpvfNei = vf.boundaryField()[patchi].patchNeighbourField();
            const deviceField<Type>& pvfNei = tpvfNei.cref();
            const deviceField<scalar>& pLambda = tlambdas.cref().boundaryField()[patchi];

            std::visit
            (
                [
                    patchSize,
                    &pvfInt,
                    &pvfNei,
                    &pLambda,
                    &psf
                ]
                (const auto& exec)
                {
                    exec.template interpolateCoupledBoundary<Type>
                    (
                        patchSize,
                        pvfInt,
                        pvfNei,
                        pLambda,
                        psf
                    );
                },
                exec_
            );

        }
        else
        {
            const deviceField<Type>& pvf = vf.boundaryField()[patchi];

            std::visit
            (
                [
                    patchSize,
                    &pvf,
                    &psf
                ]
                (const auto& exec)
                {
                    exec.template interpolateBoundary<Type>
                    (
                        patchSize,
                        pvf,
                        psf
                    );
                },
                exec_
            );

        }
    }
    deviceSynchronize();

    return tsf;
}

template<class Type>
Foam::tmp<Foam::deviceGeometricField<Type, Foam::fvsPatchField, Foam::surfaceMesh>>
Foam::deviceSurfaceInterpolationScheme<Type>::interpolate
(
    const deviceGeometricField<Type, fvPatchField, volMesh>& vf
) const
{
    if (deviceSurfaceInterpolationScheme<Type>::debug)
    {
        InfoInFunction
            << "Interpolating "
            // << vf.type() << " "
            << vf.name()
            << " from cells to faces"
            << endl;
    }

    tmp<deviceGeometricField<Type, fvsPatchField, surfaceMesh>> tsf
        = interpolate(vf, weights(vf));

    if (corrected())
    {
        Info << "Missing explicit correction implementation" << nl;
        NotImplemented;
        // tsf.ref() += correction(vf);
    }

    return tsf;
}

// ************************************************************************* //

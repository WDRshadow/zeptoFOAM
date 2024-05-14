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

\*---------------------------------------------------------------------------*/


// ************************************************************************* //

#include "deviceSurfaceInterpolationScheme.H"
#include "deviceField.H"
#include "kernels.H"
#include <cstdio>
#include <cmath>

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

// --------------------------------------------------------------------------------------------
    for (int facei = 0; facei < nFaces; ++facei)
    {
        sfi[facei] = Sfi[facei] &
                    (
                        lambda[facei]*(vfi[owner[facei]] - vfi[neighbour[facei]]) +
                        vfi[neighbour[facei]]
                    );
    }
// --------------------------------------------------------------------------------------------

    const label numPatches = vf.mesh().boundaryMesh().size();
    for (label patchi = 0; patchi < numPatches; ++patchi)
    {
        const label patchSize = vf.mesh().boundaryMesh()[patchi].size();
        const bool sync = ((patchi + 1) == numPatches);

        const deviceField<vector>& pSf = Sf.boundaryField()[patchi];
        deviceField<typename innerProduct<vector, Type>::type>& psf = tsf.ref().boundaryField()[patchi];

        if (vf.boundaryField()[patchi].coupled())
        {
            tmp<deviceField<Type>> tpvfInt = vf.boundaryField()[patchi].patchInternalField();
            const deviceField<Type>& pvfInt = tpvfInt.cref();
            tmp<deviceField<Type>> tpvfNei = vf.boundaryField()[patchi].patchNeighbourField();
            const deviceField<Type>& pvfNei = tpvfNei.cref();
            const deviceField<scalar>& pLambda = tlambdas.cref().boundaryField()[patchi];

// --------------------------------------------------------------------------------------------
            for (int facei = 0; facei < patchSize; ++facei)
            {
                psf[facei] = pSf[facei] &
                            (
                                pLambda[facei]*(pvfInt[facei] - pvfNei[facei]) +
                                pvfNei[facei]
                            );
            }
// --------------------------------------------------------------------------------------------

        }
        else
        {
            const deviceField<Type>& pvf = vf.boundaryField()[patchi];

// --------------------------------------------------------------------------------------------
            for (int facei = 0; facei < patchSize; ++facei)
            {
                psf[facei] = pSf[facei] & pvf[facei];
            }
// --------------------------------------------------------------------------------------------

        }
    }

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
    const deviceSurfaceVectorField& Sf,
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
            typename Foam::innerProduct<Foam::vector, Type>::type,
            Foam::fvsPatchField,
            Foam::surfaceMesh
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

// --------------------------------------------------------------------------------------------
    for (int facei = 0; facei < nFaces; ++facei)
    {
        sfi[facei] = lambda[facei]*(vfi[owner[facei]] - vfi[neighbour[facei]])
                    + vfi[neighbour[facei]];
    }
// --------------------------------------------------------------------------------------------

    const label numPatches = vf.mesh().boundaryMesh().size();
    for (label patchi = 0; patchi < numPatches; ++patchi)
    {
        const label patchSize = vf.mesh().boundaryMesh()[patchi].size();
        const bool sync = ((patchi + 1) == numPatches);

        deviceField<Type>& psf = tsf.ref().boundaryField()[patchi];

        if (vf.boundaryField()[patchi].coupled())
        {
            tmp<deviceField<Type>> tpvfInt = vf.boundaryField()[patchi].patchInternalField();
            const deviceField<Type>& pvfInt = tpvfInt.cref();
            tmp<deviceField<Type>> tpvfNei = vf.boundaryField()[patchi].patchNeighbourField();
            const deviceField<Type>& pvfNei = tpvfNei.cref();
            const deviceField<scalar>& pLambda = tlambdas.cref().boundaryField()[patchi];

// --------------------------------------------------------------------------------------------
            for (int facei = 0; facei < patchSize; ++facei)
            {
                psf[facei] = pLambda[facei]*(pvfInt[facei] - pvfNei[facei])
                            + pvfNei[facei];
            }
// --------------------------------------------------------------------------------------------

        }
        else
        {
            const deviceField<Type>& pvf = vf.boundaryField()[patchi];

// --------------------------------------------------------------------------------------------
            for (int facei = 0; facei < patchSize; ++facei)
            {
                psf[facei] = pvf[facei];
            }
// --------------------------------------------------------------------------------------------

        }
    }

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
// * * * * * * * * * * * *  Explicit instantiations * * * * * * * * * * * *  //

#define makecpuSurfaceInterpolationSchemeDotInterpolate(Type)                      \
    template Foam::tmp                                                             \
    <                                                                              \
        Foam::deviceGeometricField                                                 \
        <                                                                          \
            typename Foam::innerProduct<Foam::vector, Foam::Type>::type,           \
            Foam::fvsPatchField,                                                   \
            Foam::surfaceMesh                                                      \
        >                                                                          \
    >                                                                              \
    Foam::deviceSurfaceInterpolationScheme<Foam::Type>::dotInterpolate             \
    (                                                                              \
        const deviceGeometricField<Foam::vector, fvsPatchField, surfaceMesh>& Sf,  \
        const deviceGeometricField<Foam::Type, fvPatchField, volMesh>& vf          \
    ) const;

#define makecpuSurfaceInterpolationSchemeInterpolate(Type)                         \
    template Foam::tmp                                                             \
    <                                                                              \
        Foam::deviceGeometricField                                                 \
        <                                                                          \
            Foam::Type,                                                            \
            Foam::fvsPatchField,                                                   \
            Foam::surfaceMesh                                                      \
        >                                                                          \
    >                                                                              \
    Foam::deviceSurfaceInterpolationScheme<Foam::Type>::interpolate                \
    (                                                                              \
        const deviceGeometricField<Foam::Type, fvPatchField, volMesh>& vf          \
    ) const;

#define makecpuSurfaceInterpolationScheme(Type)                                    \
    makecpuSurfaceInterpolationSchemeDotInterpolate(Type)                          \
    makecpuSurfaceInterpolationSchemeInterpolate(Type)

makecpuSurfaceInterpolationScheme(scalar)
makecpuSurfaceInterpolationScheme(vector)
makecpuSurfaceInterpolationScheme(tensor)

// ************************************************************************* //

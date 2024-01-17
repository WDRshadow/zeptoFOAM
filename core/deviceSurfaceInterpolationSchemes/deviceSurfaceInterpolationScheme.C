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
#include "kernels.H"
#ifdef have_cuda
#include "cudaField.H"
#include "cudaSurfaceInterpolationSchemes.cuh"
#else
#include "cpuField.H"
#include "cpuSurfaceInterpolationSchemes.H"
#endif


// * * * * * * * * * * * * * * * * * Selectors * * * * * * * * * * * * * * * //

template<template<class> class deviceField, class Type>
Foam::tmp<Foam::deviceSurfaceInterpolationScheme<deviceField, Type>>
Foam::deviceSurfaceInterpolationScheme<deviceField, Type>::New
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

    if (deviceSurfaceInterpolationScheme<deviceField, Type>::debug)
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


// * * * * * * * * * * * * * * * Member Functions  * * * * * * * * * * * * * //

template<template<class> class deviceField, class Type>
Foam::tmp
<
    Foam::deviceSurfaceField
    <
        deviceField,
        typename Foam::innerProduct<Foam::vector, Type>::type
    >
>
Foam::deviceSurfaceInterpolationScheme<deviceField, Type>::dotInterpolate
(
    const deviceField<Foam::vector>& Sf,
    const deviceVolumeField<deviceField, Type>& vf
) const
{
    if (deviceSurfaceInterpolationScheme<deviceField, Type>::debug)
    {
        InfoInFunction
            << "Interpolating "
            // << vf.type() << " "
            << vf.name()
            << " from cells to faces"
            << endl;
    }

    Info << "Foam::deviceSurfaceInterpolationScheme<deviceField, Type>::dotInterpolate" << nl;

    tmp
    <
        deviceSurfaceField
        <
            deviceField,
            typename Foam::innerProduct<Foam::vector, Type>::type
        >
    > tsf
    (
        new deviceSurfaceField
        <
            deviceField,
            typename Foam::innerProduct<Foam::vector, Type>::type
        >
        (
            vf.name(),
            vf.mesh()
        )
    );

    kernels::dotInterpolateInternal
    <
        pTraits<typename Foam::innerProduct<Foam::vector, Type>::type>::nComponents
    >
    (
        vf.mesh().nInternalFaces(),
        vf.mesh().owner().cdata(),
        vf.mesh().neighbour().cdata(),
        reinterpret_cast<const double*>(vf.mesh().Sf().cdata()),
        reinterpret_cast<const double*>(vf.internalField().cdata()),
        reinterpret_cast<const double*>(this->weights(vf).internalField().cdata()),
        reinterpret_cast<double*>(tsf.ref().internalField().data())
    );

    const label numPatches = vf.mesh().boundaryMesh().size();
    for (label patchi = 0; patchi < numPatches; ++patchi)
    {
        kernels::dotInterpolateBoundary
        <
            pTraits<typename Foam::innerProduct<Foam::vector, Type>::type>::nComponents
        >
        (
            vf.mesh().boundaryMesh()[patchi].begin(),
            vf.mesh().boundaryMesh()[patchi].end(),
            reinterpret_cast<const double*>(vf.mesh().Sf().cdata()),
            reinterpret_cast<const double*>(vf.boundaryField()[patchi].cdata()),
            reinterpret_cast<double*>(tsf.ref().boundaryField()[patchi].data())
        );
    }
    deviceSynchronize();

    // tsf.ref().oriented() = Sf.oriented();

    if (corrected())
    {
        Info << "Missing explicit correction implementation" << nl;
        // tsf.ref() += Sf & correction(vf);
    }

    return tsf;
}

template<template<class> class deviceField, class Type>
Foam::tmp
<
    Foam::deviceSurfaceField
    <
        deviceField,
        typename Foam::innerProduct<Foam::vector, Type>::type
    >
>
Foam::deviceSurfaceInterpolationScheme<deviceField, Type>::dotInterpolate
(
    const deviceField<Foam::vector>& Sf,
    const tmp<deviceVolumeField<deviceField, Type>>& tvf
) const
{
    tmp
    <
        deviceSurfaceField
        <
            deviceField,
            typename Foam::innerProduct<Foam::vector, Type>::type
        >
    > tSfDotinterpVf = dotInterpolate(Sf, tvf());

    tvf.clear();
    return tSfDotinterpVf;
}

template<template<class> class deviceField, class Type>
Foam::tmp<Foam::deviceSurfaceField<deviceField, Type>>
Foam::deviceSurfaceInterpolationScheme<deviceField, Type>::interpolate
(
    const deviceVolumeField<deviceField, Type>& vf
) const
{
    if (deviceSurfaceInterpolationScheme<deviceField, Type>::debug)
    {
        InfoInFunction
            << "Interpolating "
            // << vf.type() << " "
            << vf.name()
            << " from cells to faces"
            << endl;
    }

    Info << "Foam::deviceSurfaceInterpolationScheme<deviceField, Type>::interpolate" << nl;

    tmp<deviceSurfaceField<deviceField, Type>> tsf
    (
        new deviceSurfaceField<deviceField, Type>
        (
            vf.name(),
            vf.mesh()
        )
    );

    kernels::interpolateInternal<pTraits<Type>::nComponents>
    (
        vf.mesh().nInternalFaces(),
        vf.mesh().owner().cdata(),
        vf.mesh().neighbour().cdata(),
        reinterpret_cast<const double *>(vf.internalField().cdata()),
        reinterpret_cast<const double *>(vf.mesh().weights().internalField().cdata()),
        reinterpret_cast<double *>(tsf.ref().internalField().data())
    );

    const label numPatches = vf.mesh().boundaryMesh().size();
    for (label patchi = 0; patchi < numPatches; ++patchi)
    {
        kernels::interpolateBoundary<pTraits<Type>::nComponents>
        (
            vf.mesh().boundaryMesh()[patchi].begin(),
            vf.mesh().boundaryMesh()[patchi].end(),
            reinterpret_cast<const double *>(vf.boundaryField()[patchi].cdata()),
            reinterpret_cast<double *>(tsf.ref().boundaryField()[patchi].data())
        );
    }
    deviceSynchronize();

    if (corrected())
    {
        Info << "Missing explicit correction implementation" << nl;
        // tsf.ref() += correction(vf);
    }

    return tsf;
}

// ************************************************************************* //

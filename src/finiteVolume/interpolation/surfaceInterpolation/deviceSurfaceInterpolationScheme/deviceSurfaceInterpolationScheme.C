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

template<template<class> class deviceField, class Type>
Foam::tmp<Foam::deviceSurfaceInterpolationScheme<deviceField, Type>>
Foam::deviceSurfaceInterpolationScheme<deviceField, Type>::New
(
    const fvMesh& mesh,
    const deviceSurfaceField<deviceField, scalar>& faceFlux,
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

    if (deviceSurfaceInterpolationScheme<deviceField, Type>::debug)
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
    const Foam::deviceSurfaceField<deviceField, Foam::vector>& Sf,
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
Foam::tmp<Foam::deviceSurfaceField<deviceField,Type>>
Foam::deviceSurfaceInterpolationScheme<deviceField, Type>::interpolate
(
    const tmp<deviceVolumeField<deviceField, Type>>& tvf
) const
{
    tmp<deviceSurfaceField<deviceField,Type>> tinterpVf
        = interpolate(tvf());
    tvf.clear();
    return tinterpVf;
}
// ************************************************************************* //

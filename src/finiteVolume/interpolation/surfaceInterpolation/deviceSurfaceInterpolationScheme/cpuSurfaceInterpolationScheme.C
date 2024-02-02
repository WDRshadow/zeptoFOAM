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
#include "cpuField.H"
#include "kernels.H"
#include <cstdio>
#include <cmath>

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

    const label nComps = pTraits<typename Foam::innerProduct<Foam::vector, Type>::type>::nComponents;
    const int* owner = vf.mesh().owner().cdata();
    const int* neighbour = vf.mesh().neighbour().cdata();
    const double* SfPtr = reinterpret_cast<const double*>(vf.mesh().Sf().cdata());
    const double* vfPtr = reinterpret_cast<const double*>(vf.internalField().cdata());
    const double* weights = reinterpret_cast<const double*>(this->weights(vf).internalField().cdata());
    double* sf = reinterpret_cast<double*>(tsf.ref().internalField().data());
    for (int facei = 0; facei < vf.mesh().nInternalFaces(); ++facei)
    {
        // Extract indices
        int own = owner[facei];
        int nei = neighbour[facei];

        sf[facei] = 0.;
        for (int cmpt = 0; cmpt < nComps; ++cmpt)
        {
            sf[facei] += SfPtr[cmpt + facei*3] * (weights[facei]*(vfPtr[cmpt + own*nComps] - vfPtr[cmpt + nei*nComps])
                        + vfPtr[cmpt + nei*nComps]);
        }
    }

    const label numPatches = vf.mesh().boundaryMesh().size();
    for (label patchi = 0; patchi < numPatches; ++patchi)
    {
        const int beginFace = vf.mesh().boundaryMesh()[patchi].begin();
        const int endFace = vf.mesh().boundaryMesh()[patchi].end();
        const double* vfPtr = reinterpret_cast<const double*>(vf.boundaryField()[patchi].cdata());
        double* sf = reinterpret_cast<double*>(tsf.ref().boundaryField()[patchi].data());
        for (int facei = beginFace; facei < endFace; ++facei)
        {
            int iLocFace = facei - beginFace;
            sf[iLocFace] = 0.;
            for (int cmpt = 0; cmpt < nComps; ++cmpt)
            {
                sf[iLocFace] += SfPtr[cmpt + facei*3] * vfPtr[cmpt + iLocFace*nComps];
            }
        }
    }

    // tsf.ref().oriented() = Sf.oriented();

    if (corrected())
    {
        Info << "Missing explicit correction implementation" << nl;
        // tsf.ref() += Sf & correction(vf);
    }

    return tsf;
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

    const label nComps = pTraits<Type>::nComponents;
    const int* owner = vf.mesh().owner().cdata();
    const int* neighbour = vf.mesh().neighbour().cdata();
    const double* vfPtr = reinterpret_cast<const double *>(vf.internalField().cdata());
    const double* weights = reinterpret_cast<const double *>(vf.mesh().weights().internalField().cdata());
    double* sf = reinterpret_cast<double *>(tsf.ref().internalField().data());
    // Computation
    for (int facei = 0; facei < vf.mesh().nInternalFaces(); ++facei)
    {
        // Extract indices
        int own = owner[facei];
        int nei = neighbour[facei];

        // Get the interpolation coefficient
        double weight = weights[facei];

        for (int cmpt = 0; cmpt < nComps; ++cmpt)
        {
            sf[cmpt + facei*nComps] = weight * (vfPtr[cmpt + own*nComps] - vfPtr[cmpt + nei*nComps])
                                    + vfPtr[cmpt + nei*nComps];
        }
    }

    const label numPatches = vf.mesh().boundaryMesh().size();
    for (label patchi = 0; patchi < numPatches; ++patchi)
    {
        const label nComp = pTraits<Type>::nComponents;
        const int beginFace = vf.mesh().boundaryMesh()[patchi].begin();
        const int endFace = vf.mesh().boundaryMesh()[patchi].end();
        const double* vfPtr = reinterpret_cast<const double *>(vf.boundaryField()[patchi].cdata());
        double* sf = reinterpret_cast<double *>(tsf.ref().boundaryField()[patchi].data());
        // Computation
        int nBoundaryFaces = endFace - beginFace;
        for (int facei = 0; facei < nBoundaryFaces; ++facei)
        {
            for (int cmpt = 0; cmpt < nComps; ++cmpt)
            {
                sf[cmpt + facei*nComps] = vfPtr[cmpt + facei*nComps];
            }
        }
    }

    if (corrected())
    {
        Info << "Missing explicit correction implementation" << nl;
        // tsf.ref() += correction(vf);
    }

    return tsf;
}

// * * * * * * * * * * * *  Explicit instantiations * * * * * * * * * * * *  //

#define makecpuSurfaceInterpolationSchemeDotInterpolate(Type)                          \
    template Foam::tmp                                                                 \
    <                                                                                  \
        Foam::deviceSurfaceField                                                       \
        <                                                                              \
            Foam::cpuField,                                                            \
            typename Foam::innerProduct<Foam::vector, Foam::Type>::type                \
        >                                                                              \
    >                                                                                  \
    Foam::deviceSurfaceInterpolationScheme<Foam::cpuField, Foam::Type>::dotInterpolate \
    (                                                                                  \
        const cpuField<Foam::vector>& Sf,                                              \
        const deviceVolumeField<cpuField, Foam::Type>& vf                              \
    ) const;

#define makecpuSurfaceInterpolationSchemeInterpolate(Type)                          \
    template Foam::tmp<Foam::deviceSurfaceField<Foam::cpuField, Foam::Type>>        \
    Foam::deviceSurfaceInterpolationScheme<Foam::cpuField, Foam::Type>::interpolate \
    (                                                                               \
        const deviceVolumeField<Foam::cpuField, Foam::Type>& vf                     \
    ) const;

#define makecpuSurfaceInterpolationScheme(Type)           \
    makecpuSurfaceInterpolationSchemeDotInterpolate(Type) \
    makecpuSurfaceInterpolationSchemeInterpolate(Type)    \

makecpuSurfaceInterpolationScheme(scalar)
makecpuSurfaceInterpolationScheme(vector)

// ************************************************************************* //

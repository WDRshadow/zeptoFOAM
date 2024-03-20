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
     const Foam::deviceVolumeField<deviceField, Type>& vf,
     const Foam::tmp<Foam::deviceSurfaceField<deviceField, Foam::scalar>>& tlambdas
)
{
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
    const label nComps = pTraits<Type>::nComponents;
    const int* owner = vf.mesh().owner().cdata();
    const int* neighbour = vf.mesh().neighbour().cdata();
    const double* SfPtr = reinterpret_cast<const double*>(Sf.internalField().cdata());
    const double* vfPtr = reinterpret_cast<const double*>(vf.internalField().cdata());
//    const double* weights = reinterpret_cast<const double*>(this->weights(vf).internalField().cdata());
    const double* weights = reinterpret_cast<const double*>(tlambdas.cref().internalField().cdata());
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
        const double* vfPtr = reinterpret_cast<const double*>(vf.boundaryField()[patchi].cdata());
        const double* SfPtr = reinterpret_cast<const double*>(Sf.boundaryField()[patchi].cdata());
        double* sf = reinterpret_cast<double*>(tsf.ref().boundaryField()[patchi].data());

        if (vf.boundaryField()[patchi].coupled())
        {
            const double* vfIntPtr = reinterpret_cast<const double*>(vf.boundaryField()[patchi].patchInternalField()().cdata());
            const double* vfNeiPtr = reinterpret_cast<const double*>(vf.boundaryField()[patchi].patchNeighbourField().cref().cdata());
            const double* pLambda = reinterpret_cast<const double*>(tlambdas.cref().boundaryField()[patchi].cdata());
            for (int facei = 0; facei < vf.mesh().boundaryMesh()[patchi].size(); ++facei)
            {
                sf[facei] = 0.0;
                const scalar t = pLambda[facei];
                for (int cmpt = 0; cmpt < nComps; ++cmpt)
                {
                    const scalar rightElem = vfNeiPtr[cmpt+facei*nComps]*(1-t) + vfIntPtr[cmpt+facei*nComps]*t;
                    sf[facei] += SfPtr[cmpt + facei*3] * rightElem;
                }
            }

        }
        else
        {
            for (int facei = 0; facei < vf.mesh().boundaryMesh()[patchi].size(); ++facei)
            {
                sf[facei] = 0.0;
                for (int cmpt = 0; cmpt < nComps; ++cmpt)
                {
                    sf[facei] += SfPtr[cmpt + facei*3] * vfPtr[cmpt + facei*nComps];
                }
            }
        }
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
    const Foam::deviceSurfaceField<deviceField, Foam::vector>& Sf,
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
    > tsf = dotInterpolate(Sf, vf, weights(vf));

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
    const deviceVolumeField<deviceField, Type>& vf,
    const tmp<deviceSurfaceField<deviceField,scalar>>& tlambdas
)
{

    tmp
    <
        deviceSurfaceField
        <
            deviceField,
            Type
        >
    > tsf
    (
        new deviceSurfaceField
        <
            deviceField,
            Type
        >
        (
            vf.name(),
            vf.mesh()
        )
    );
    const label nComps = pTraits<Type>::nComponents;
    const int* owner = vf.mesh().owner().cdata();
    const int* neighbour = vf.mesh().neighbour().cdata();
    const double* vfPtr = reinterpret_cast<const double*>(vf.internalField().cdata());
    const double* weights = reinterpret_cast<const double*>(tlambdas.cref().internalField().cdata());
    double* sf = reinterpret_cast<double*>(tsf.ref().internalField().data());
    for (int facei = 0; facei < vf.mesh().nInternalFaces(); ++facei)
    {
        // Extract indices
        int own = owner[facei];
        int nei = neighbour[facei];

        sf[facei] = 0.;
        for (int cmpt = 0; cmpt < nComps; ++cmpt)
        {
            sf[facei] += weights[facei]*(vfPtr[cmpt + own*nComps] - vfPtr[cmpt + nei*nComps])
                        + vfPtr[cmpt + nei*nComps];
        }
    }

    const label numPatches = vf.mesh().boundaryMesh().size();
    for (label patchi = 0; patchi < numPatches; ++patchi)
    {
        const double* vfPtr = reinterpret_cast<const double*>(vf.boundaryField()[patchi].cdata());
        double* sf = reinterpret_cast<double*>(tsf.ref().boundaryField()[patchi].data());

        if (vf.boundaryField()[patchi].coupled())
        {
            const double* vfIntPtr = reinterpret_cast<const double*>(vf.boundaryField()[patchi].patchInternalField()().cdata());
            const double* vfNeiPtr = reinterpret_cast<const double*>(vf.boundaryField()[patchi].patchNeighbourField()().cdata());
            const double* pLambda = reinterpret_cast<const double*>(tlambdas.cref().boundaryField()[patchi].cdata());
            for (int facei = 0; facei < vf.mesh().boundaryMesh()[patchi].size(); ++facei)
            {
                sf[facei] = 0.0;
                const scalar t = pLambda[facei];
                for (int cmpt = 0; cmpt < nComps; ++cmpt)
                {
                    sf[facei] += vfNeiPtr[cmpt+facei*nComps]*(1-t) + vfIntPtr[cmpt+facei*nComps]*t;
                }
            }

        }
        else
        {
            for (int facei = 0; facei < vf.mesh().boundaryMesh()[patchi].size(); ++facei)
            {
                sf[facei] = 0.0;
                for (int cmpt = 0; cmpt < nComps; ++cmpt)
                {
                    sf[facei] += vfPtr[cmpt + facei*nComps];
                }
            }
        }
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

    tmp<deviceSurfaceField<deviceField,Type>> tsf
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
        const deviceSurfaceField<cpuField, Foam::vector>& Sf,                          \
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

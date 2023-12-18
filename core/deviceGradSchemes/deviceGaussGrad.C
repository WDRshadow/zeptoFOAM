/*---------------------------------------------------------------------------*\
  =========                 |
  \\      /  F ield         | OpenFOAM: The Open Source CFD Toolbox
   \\    /   O peration     |
    \\  /    A nd           | www.openfoam.com
     \\/     M anipulation  |
-------------------------------------------------------------------------------
    Copyright (C) 2011-2016 OpenFOAM Foundation
    Copyright (C) 2018-2021 OpenCFD Ltd.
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

#include "deviceGaussGrad.H"
#include "kernels.H"
#ifdef have_cuda
#include "cudaField.H"
#include "cudaGaussGradSchemes.cuh"
#else
#include "cpuField.H"
#include "cpuGaussGradSchemes.H"
#endif


// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

template<template<class> class deviceField, class Type>
Foam::tmp
<
    Foam::deviceVolumeField
    <
        deviceField,
        typename Foam::outerProduct<Foam::vector, Type>::type
    >
>
Foam::fv::deviceGaussGrad<deviceField, Type>::gradf
(
    const deviceSurfaceField<deviceField, Type>& ssf,
    const word& name
)
{
    typedef typename outerProduct<vector, Type>::type GradType;
    typedef deviceVolumeField<deviceField, GradType> GradFieldType;

    const deviceMesh<deviceField>& mesh = ssf.mesh();

    Info << "Foam::fv::deviceGaussGrad<deviceField, Type>::gradf" << nl;

    tmp<GradFieldType> tgGrad
    (
        new GradFieldType
        (
            name,
            mesh
        )
    );

    GradFieldType& gGrad = tgGrad.ref();

    kernels::computeGaussGradInternal<pTraits<Type>::nComponents>
    (
        ssf.mesh().nInternalFaces(),
        ssf.mesh().owner().cdata(),
        ssf.mesh().neighbour().cdata(),
        reinterpret_cast<const double *>(ssf.mesh().Sf().cdata()),
        reinterpret_cast<const double *>(ssf.internalField().cdata()),
        reinterpret_cast<double *>(gGrad.internalField().data())
    );
    deviceSynchronize();

    const label numPatches = ssf.mesh().boundaryMesh().size();
    for (label patchi = 0; patchi<numPatches; ++patchi)
    {
        kernels::computeGaussGradBoundary<pTraits<Type>::nComponents>
        (
            ssf.mesh().boundaryMesh()[patchi].begin(),
            ssf.mesh().boundaryMesh()[patchi].end(),
            ssf.mesh().owner().cdata(),
            reinterpret_cast<const double *>(ssf.mesh().Sf().cdata()),
            reinterpret_cast<const double*>(ssf.boundaryField()[patchi].cdata()),
            reinterpret_cast<double *>(gGrad.internalField().data())
        );
    }
    deviceSynchronize();

    // TODO: missing volume scaling and boundary conditions corrections
    // gGrad.internalField() /= ssf.mesh().V();

    return tgGrad;
}


template<template<class> class deviceField, class Type>
Foam::tmp
<
    Foam::deviceVolumeField
    <
        deviceField,
        typename Foam::outerProduct<Foam::vector, Type>::type
    >
>
Foam::fv::deviceGaussGrad<deviceField, Type>::calcGrad
(
    const deviceVolumeField<deviceField, Type>& vsf,
    const word& name
) const
{
    typedef typename outerProduct<vector, Type>::type GradType;
    typedef deviceVolumeField<deviceField, GradType> GradFieldType;

    Info << "Foam::fv::deviceGaussGrad<deviceField, Type>::calcGrad" << nl;

    tmp<GradFieldType> tgGrad
    (
        gradf(tinterpScheme_().interpolate(vsf), name)
    );
    GradFieldType& gGrad = tgGrad.ref();

    // TODO missing implementation
    correctBoundaryConditions(vsf, gGrad);

    return tgGrad;
}


template<template<class> class deviceField, class Type>
void Foam::fv::deviceGaussGrad<deviceField, Type>::correctBoundaryConditions
(
    const deviceVolumeField<deviceField, Type>& vsf,
    deviceVolumeField
    <
        deviceField,
        typename outerProduct<vector, Type>::type
    >& gGrad
)
{
    /*auto& gGradbf = gGrad.boundaryFieldRef();

    forAll(vsf.boundaryField(), patchi)
    {
        if (!vsf.boundaryField()[patchi].coupled())
        {
            const vectorField n
            (
                vsf.mesh().Sf().boundaryField()[patchi]
              / vsf.mesh().magSf().boundaryField()[patchi]
            );

            gGradbf[patchi] += n *
            (
                vsf.boundaryField()[patchi].snGrad()
              - (n & gGradbf[patchi])
            );
        }
     }*/
}

// ************************************************************************* //

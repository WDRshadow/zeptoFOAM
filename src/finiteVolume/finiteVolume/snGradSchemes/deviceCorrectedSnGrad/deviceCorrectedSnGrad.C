/*---------------------------------------------------------------------------*\
  =========                 |
  \\      /  F ield         | OpenFOAM: The Open Source CFD Toolbox
   \\    /   O peration     |
    \\  /    A nd           | www.openfoam.com
     \\/     M anipulation  |
-------------------------------------------------------------------------------
    Copyright (C) 2011-2016 OpenFOAM Foundation
    Copyright (C) 2021 OpenCFD Ltd.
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

#include "deviceCorrectedSnGrad.H"
#include "deviceVolumeField.H"
#include "deviceSurfaceField.H"
#include "deviceLinear.H"
#include "deviceGradScheme.H"

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

namespace Foam
{

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

namespace fv
{

// * * * * * * * * * * * * * * * Member Functions  * * * * * * * * * * * * * //

template<template<class> class deviceField, class Type>
tmp<deviceSurfaceField<deviceField, Type>>
deviceCorrectedSnGrad<deviceField, Type>::fullGradCorrection
(
    const deviceVolumeField<deviceField, Type>& vf
) const
{
    const deviceMesh<deviceField>& mesh = vf.mesh();

    // construct GeometricField<Type, fvsPatchField, surfaceMesh>
    tmp<deviceSurfaceField<deviceField, Type>> tssf =
        deviceLinear<deviceField, typename outerProduct<vector, Type>::type>(mesh.openFoamMesh()).dotInterpolate
        (
            mesh.nonOrthCorrectionVectors().internalField(), // TODO: Convert surface mesh quantities from deviceField to deviceSurfaceField 
            deviceGradScheme<deviceField, Type>::New
            (
                mesh.openFoamMesh(),
                mesh.openFoamMesh().gradScheme("grad(" + vf.name() + ')')
            )().grad(vf, "grad(" + vf.name() + ')')
        );
    tssf.ref().rename("snGradCorr(" + vf.name() + ')');

    return tssf;
}

template<template<class> class deviceField, class Type>
tmp<deviceSurfaceField<deviceField, Type>>
deviceCorrectedSnGrad<deviceField, Type>::correction
(
    const deviceVolumeField<deviceField, Type>& vf
) const
{
    const deviceMesh<deviceField>& mesh = vf.mesh();

    // construct GeometricField<Type, fvsPatchField, surfaceMesh>
    tmp<deviceSurfaceField<deviceField, Type>> tssf
    (
        new deviceSurfaceField<deviceField, Type>
        (
            "tssf",
            mesh
        )
    );
    deviceSurfaceField<deviceField, Type>& ssf = tssf.ref();
    // ssf.setOriented(); TODO

    for (label cmpt = 0; cmpt < pTraits<Type>::nComponents; ++cmpt)
    {
        ssf.replace
        (
            cmpt,
            deviceCorrectedSnGrad<deviceField, typename pTraits<Type>::cmptType>(mesh.openFoamMesh())
           .fullGradCorrection(vf.component(cmpt))
        );
    }

    return tssf;

}


// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

} // End namespace fv

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

} // End namespace Foam

// * * * * * * * * * * * * * Explicit instantiations  * * * * * * * * * * *  //

// ************************************************************************* //

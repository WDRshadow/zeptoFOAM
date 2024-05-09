/*---------------------------------------------------------------------------*\
  =========                 |
  \\      /  F ield         | OpenFOAM: The Open Source CFD Toolbox
   \\    /   O peration     |
    \\  /    A nd           | www.openfoam.com
     \\/     M anipulation  |
-------------------------------------------------------------------------------
    Copyright (C) 2011-2017 OpenFOAM Foundation
    Copyright (C) 2016-2022 OpenCFD Ltd.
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

#include "deviceGaussGrad.H"
#include "kernels.H"
#include "deviceField.H"

// * * * * * * * * * * * *  Public Member Functions * * * * * * * * * * * *  //

template<class Type>
Foam::tmp
<
    Foam::deviceGeometricField
    <
        typename Foam::outerProduct<Foam::vector, Type>::type,
        Foam::fvPatchField,
        Foam::volMesh
    >
>
Foam::fv::deviceGaussGrad<Type>::gradf
(
    const deviceGeometricField<Type, fvsPatchField, surfaceMesh>& ssf,
    const word& name
)
{
    typedef typename outerProduct<vector, Type>::type GradType;
    typedef deviceGeometricField<GradType, fvPatchField, volMesh> GradFieldType;

    const deviceMesh& mesh = ssf.mesh();

    tmp<GradFieldType> tgGrad
    (
        new GradFieldType
        (
            name,
            mesh,
            "zeroGradient"
        )
    );

    GradFieldType& gGrad = tgGrad.ref();

    const label nComps = pTraits<Type>::nComponents;
    const deviceField<label>& owner = ssf.mesh().owner();
    const deviceField<label>& neighbour = ssf.mesh().neighbour();
    const deviceField<vector>& Sf = ssf.mesh().Sf().internalField();

    deviceField<GradType>& igGrad = gGrad.internalField();
    const deviceField<Type>& issf = ssf.internalField();

    for(label facei=0; facei < ssf.mesh().nInternalFaces(); ++facei)
    {

        const GradType Sfssf = Sf[facei]*issf[facei];;

        igGrad[owner[facei]] += Sfssf;
        igGrad[neighbour[facei]] -= Sfssf;
    }

    const label numPatches = ssf.mesh().boundaryMesh().size();
    for (label patchi = 0; patchi<numPatches; ++patchi)
    {
        const label beginFace = ssf.mesh().boundaryMesh()[patchi].begin();
        const label endFace = ssf.mesh().boundaryMesh()[patchi].end();

        const deviceField<vector>& pSf = ssf.mesh().Sf().boundaryField()[patchi];

        const deviceField<Type>& pssf = ssf.boundaryField()[patchi];

        for(label facei=beginFace; facei < endFace; ++facei)
        {
            int iPatchFace = facei - beginFace;

            igGrad[owner[facei]] += pSf[iPatchFace]*pssf[iPatchFace];
        }
    }

    gGrad.internalField() /= ssf.mesh().V();

    gGrad.correctBoundaryConditions();

    return tgGrad;
}

template<class Type>
void Foam::fv::deviceGaussGrad<Type>::correctBoundaryConditions
(
    const deviceGeometricField<Type, fvPatchField, volMesh>& vsf,
    deviceGeometricField
    <
        typename outerProduct<vector, Type>::type,
        fvPatchField,
        volMesh
    >& gGrad
)
{
    auto& gGradbf = gGrad.boundaryField();
    for (label patchi=0; patchi < vsf.boundaryField().numPatches(); ++patchi)
    {
        tmp<deviceField<Type>> snGrad = tmp<deviceField<Type>>::New(vsf.boundaryField()[patchi].snGrad());
        const Type* snGradPtr = vsf.boundaryField()[patchi].snGrad()().cdata();
        const vector* Sf = vsf.mesh().Sf().boundaryField()[patchi].cdata();
        const scalar* magSf  = vsf.mesh().magSf().boundaryField()[patchi].cdata();
        if (!vsf.boundaryField()[patchi].coupled())
        {
            for (label facei = 0; facei < vsf.mesh().boundaryMesh()[patchi].size(); ++facei)
            {
                const vector n = Sf[facei] / magSf[facei];
                gGradbf[patchi][facei] += n *
                (
                    snGrad.ref()[facei] - (n & gGradbf[patchi][facei])
                );
            }
        }
    }
}

// * * * * * * * * * * * *  Explicit instantiations * * * * * * * * * * * *  //

template Foam::tmp
<
    Foam::deviceGeometricField
    <
        typename Foam::outerProduct<Foam::vector, Foam::scalar>::type,
        Foam::fvPatchField,
        Foam::volMesh
    >
>
Foam::fv::deviceGaussGrad<Foam::scalar>::gradf
(
    const deviceGeometricField<Foam::scalar, fvsPatchField, surfaceMesh>& ssf,
    const word& name
);

template void Foam::fv::deviceGaussGrad<Foam::scalar>::correctBoundaryConditions
(
    const deviceGeometricField<Foam::scalar, fvPatchField, volMesh>& vsf,
    deviceGeometricField
    <
        typename outerProduct<Foam::vector, Foam::scalar>::type,
        Foam::fvPatchField,
        Foam::volMesh
    >& gGrad
);

template Foam::tmp
<
    Foam::deviceGeometricField
    <
        typename Foam::outerProduct<Foam::vector, Foam::vector>::type,
        Foam::fvPatchField,
        Foam::volMesh
    >
>
Foam::fv::deviceGaussGrad<Foam::vector>::gradf
(
    const deviceGeometricField<Foam::vector, fvsPatchField, surfaceMesh>& ssf,
    const word& name
);

template void Foam::fv::deviceGaussGrad<Foam::vector>::correctBoundaryConditions
(
    const deviceGeometricField<Foam::vector, fvPatchField, volMesh>& vsf,
    deviceGeometricField
    <
        typename outerProduct<Foam::vector, Foam::vector>::type,
        Foam::fvPatchField,
        Foam::volMesh
    >& gGrad
);

// ************************************************************************* //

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
    const int* owner = ssf.mesh().owner().cdata();
    const int* neighbour = ssf.mesh().neighbour().cdata();
    const double* Sf = reinterpret_cast<const double*>(ssf.mesh().Sf().internalField().cdata());
    const double* sf = reinterpret_cast<const double*>(ssf.internalField().cdata());
    double* gGradPtr = reinterpret_cast<double*>(gGrad.internalField().data());

    for(int facei=0; facei < ssf.mesh().nInternalFaces(); ++facei)
    {
        // Get the indices of the previous and the next cell
        int own = owner[facei];
        int nei = neighbour[facei];

        double Sfssf[3*nComps];
        for(int cmpt=0; cmpt < nComps; ++cmpt)
        {
            Sfssf[nComps*0 + cmpt] = sf[cmpt + facei*nComps] * Sf[facei*3];
            Sfssf[nComps*1 + cmpt] = sf[cmpt + facei*nComps] * Sf[facei*3 + 1];
            Sfssf[nComps*2 + cmpt] = sf[cmpt + facei*nComps] * Sf[facei*3 + 2];
        }

        for(int cmpt=0; cmpt < nComps; ++cmpt)
        {
            gGradPtr[3*cmpt +     3*nComps*own] += Sfssf[3*cmpt + 0];
            gGradPtr[3*cmpt + 1 + 3*nComps*own] += Sfssf[3*cmpt + 1];
            gGradPtr[3*cmpt + 2 + 3*nComps*own] += Sfssf[3*cmpt + 2];

            gGradPtr[3*cmpt +     3*nComps*nei] -= Sfssf[3*cmpt + 0];
            gGradPtr[3*cmpt + 1 + 3*nComps*nei] -= Sfssf[3*cmpt + 1];
            gGradPtr[3*cmpt + 2 + 3*nComps*nei] -= Sfssf[3*cmpt + 2];
        }
    }

    const label numPatches = ssf.mesh().boundaryMesh().size();
    for (label patchi = 0; patchi<numPatches; ++patchi)
    {
        const int beginFace = ssf.mesh().boundaryMesh()[patchi].begin();
        const int endFace = ssf.mesh().boundaryMesh()[patchi].end();
        const double* sf = reinterpret_cast<const double*>(ssf.boundaryField()[patchi].cdata());
        const double* Sf = reinterpret_cast<const double*>(ssf.mesh().Sf().boundaryField()[patchi].cdata());
        for(int facei=beginFace; facei < endFace; ++facei)
        {
            // Extract indices
            int own = owner[facei];
            int iLocFace = facei - beginFace;

            double Sfssf[3*nComps];

            for (int cmpt=0; cmpt<nComps; cmpt++)
            {
                   //Sfssf[3*cmpt + 0] = sf[cmpt + iLocFace*nComps] * Sf[iLocFace*3];
                   //Sfssf[3*cmpt + 1] = sf[cmpt + iLocFace*nComps] * Sf[iLocFace*3 + 1];
                   //Sfssf[3*cmpt + 2] = sf[cmpt + iLocFace*nComps] * Sf[iLocFace*3 + 2];
                   Sfssf[nComps*0 + cmpt] = Sf[iLocFace*3 + 0] * sf[cmpt + iLocFace*nComps];
                   Sfssf[nComps*1 + cmpt] = Sf[iLocFace*3 + 1] * sf[cmpt + iLocFace*nComps];
                   Sfssf[nComps*2 + cmpt] = Sf[iLocFace*3 + 2] * sf[cmpt + iLocFace*nComps];
            }

            for(int cmpt=0; cmpt < nComps; ++cmpt)
            {
                gGradPtr[3*cmpt + 0 + 3*nComps*own] += Sfssf[3*cmpt + 0];
                gGradPtr[3*cmpt + 1 + 3*nComps*own] += Sfssf[3*cmpt + 1];
                gGradPtr[3*cmpt + 2 + 3*nComps*own] += Sfssf[3*cmpt + 2];
            }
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
